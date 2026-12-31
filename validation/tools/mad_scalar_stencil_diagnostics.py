"""Replay 3 fixed MAD snapshot-05500 scalar transfer rays (GRITE issue #51).

External original HDF5 required; no bundled snapshot, no Simularity dependency
or observations, no production routing/acceptance changes. The three rays are
diagnostic selections, not a representative image. Root discovery uses nested
samples and reports convergence; not a rigorous continuous isolation proof.

PYTHONPATH=validation/python:validation/tools python validation/tools/mad_scalar_stencil_diagnostics.py ORIGINAL.h5 REPORT.json --engine-revision SHA
"""
import argparse
from dataclasses import asdict
from functools import lru_cache
import hashlib
import json
import math
from pathlib import Path
import warnings

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from grite_reference.ks.backend import native_module
from grite_reference.ks.camera import pinhole_view
from grite_reference.ks.geometry import Geometry, inverse_metric, kerr_radius, metric
from grite_reference.ks.integrator import hamiltonian_rhs
from grite_reference.transfer.backend import native_camera, native_medium
from grite_reference.transfer.camera import far_field_observer, impact_parameter_grid, GOLD_HORIZON_GAP_M
from grite_reference.transfer.grmhd.hdf5 import read_dump
from grite_reference.transfer.grmhd.medium import GrmhdMedium, GrmhdPlasma
from grite_reference.transfer.grmhd.plasma import cartesian_four_vectors, magnetization
from grite_reference.transfer.integrator import launch_state
from grite_reference.transfer.units import gravitational_radius_cm_from_msun
from grite_reference.transfer.synchrotron import cyclotron_frequency_hz
from scalar_transfer_quadrature import integrate_maps

SNAPSHOT_SHA = "970c20083689e64addda326d9c6c0c7f143852779a45c0fc471fb6ffaae2fd10"
MASS = 6.5e9
M_UNIT = 3.0000000000000013e25
NU = 227.0707e9
CAMERA = 1000.
RAYS = ((35,24),(22,24),(32,32))


def root_sets_agree(a,b):
    return len(a)==len(b) and np.max(np.abs(np.asarray(a)-np.asarray(b)),initial=0.)<1e-7


def run(snapshot, output, revision):
    with Path(snapshot).open("rb") as f:
        if hashlib.file_digest(f,"sha256").hexdigest()!=SNAPSHOT_SHA:
            raise ValueError("not the exact original MAD +0.94 frame 05500")
    native=native_module()
    if native.grite_revision!=revision:
        raise ValueError("native engine revision mismatch")
    dump=read_dump(snapshot)
    g=Geometry(1.,dump.coords.a,0.)
    if g.a!=.9375 or dump.r_out!=1000.:
        raise ValueError("snapshot geometry mismatch")
    rg=gravitational_radius_cm_from_msun(MASS)
    plasma=GrmhdPlasma(dump,g,mass_msun=MASS,m_unit_g=M_UNIT,r_high=10.000000000000002,
                      r_low=1.,sigma_cut=1.,gamma_proton=5./3,gamma_electron=4./3)
    medium=GrmhdMedium(plasma)
    obs=far_field_observer(g,CAMERA,163.)
    nm,nc=native_medium(medium),native_camera(obs)
    xs,ys,*_=impact_parameter_grid(64,24.,CAMERA)
    r_stop=g.outer_horizon()+GOLD_HORIZON_GAP_M
    x=np.array([xs[r,c] for r,c in RAYS]);y=np.array([ys[r,c] for r,c in RAYS])
    native_ladder=[]
    for n in (1,8,256):
        result=native.render_transfer_batch(nc,x,y,nm,n_sub=n,r_g_cm=rg,nu_obs_hz=NU,
                    tau_cut=25.,rtol=1e-8,atol=1e-10,workers=3,r_stop=r_stop,r_emit=medium.r_max)
        native_ladder.append(dict(n_sub=n,intensity=np.asarray(result["intensity_nu"]).tolist(),
                                   tau=np.asarray(result["optical_depth"]).tolist()))
    report=dict(scope=__doc__.splitlines()[0],engine_revision=revision,snapshot_sha256=SNAPSHOT_SHA,
                mass_msun=MASS,m_unit_g=M_UNIT,r_high=10.000000000000002,r_low=1.,sigma_cut=1.,
                nu_hz=NU,camera_radius=CAMERA,inclination_deg=163.,fov_m=24.,size=64,
                native_ladder=native_ladder,rays=[])
    for row,col in RAYS:
        state0=launch_state(obs,pinhole_view(xs[row,col],ys[row,col]))
        def rhs(t,z):return -np.asarray(hamiltonian_rhs(g,*z[1:]))
        def capture(t,z):return kerr_radius(*z[1:4],g.a)-r_stop
        def escape(t,z):return kerr_radius(*z[1:4],g.a)-CAMERA
        capture.terminal=True;capture.direction=-1
        escape.terminal=True;escape.direction=1
        sol=solve_ivp(rhs,(0.,4000.),state0,rtol=1e-11,atol=1e-13,max_step=2.,
                      dense_output=True,events=(capture,escape),method="DOP853")
        if not sol.success or sum(map(len,sol.t_events))!=1:
            raise RuntimeError("unresolved independent ray")
        te=float(sol.t[-1]);terminal="capture" if len(sol.t_events[0]) else "escape"
        null=[]
        for z in sol.y.T:
            terms=inverse_metric(g,*z[1:4])*np.outer(z[4:],z[4:])
            null.append(abs(terms.sum())/max(abs(terms).sum(),1e-300))

        @lru_cache(maxsize=None)
        def state(t):
            z=sol.sol(float(t));r=kerr_radius(*z[1:4],g.a)
            if r>medium.r_max:return 0.,0.,"vacuum"
            f=nm.fluid_state(*z[1:4])
            if f["n_e"]<=0:return 0.,0.,"vacuum"
            k=z[4:];omega=-float(k@f["u_up"]);b=f["b_up"];b2=float(b@metric(g,*z[1:4])@b)
            if not (omega>0 and b2>0):
                raise RuntimeError("unsupported admitted local plasma state")
            B=math.sqrt(b2);c=float(np.clip(k@b/(omega*B),-1.,1.));s=math.sqrt((1-c)*(1+c))
            j,alpha=native.thermal_synchrotron_coefficients(omega*NU,f["n_e"],f["theta_e"],B,s)
            route=str(native.thermal_fit_status(f["theta_e"],omega*NU/cyclotron_frequency_hz(B),s))
            return j*rg/omega**2,alpha*omega*rg,route

        def sampled_route_roots(factor):
            grid=[0.]
            while grid[-1]<te:
                r=kerr_radius(*sol.sol(grid[-1])[1:4],g.a)
                cap=factor*(.02 if r<20 else .08 if r<80 else .3 if r<200 else 1.5)
                grid.append(min(te,grid[-1]+cap))
            statuses=[state(t)[2] for t in grid]
            roots=[]
            for lo,hi,a,b in zip(grid[:-1],grid[1:],statuses[:-1],statuses[1:]):
                if a==b:continue
                for _ in range(44):
                    mid=lo+(hi-lo)/2
                    if state(mid)[2]==a:lo=mid
                    else:hi=mid
                    if hi-lo<2e-11:break
                roots.append(lo+(hi-lo)/2)
            return roots
        coarse=sampled_route_roots(.25);fine=sampled_route_roots(.125)
        if not root_sets_agree(coarse,fine):
            raise RuntimeError("sampled material roots did not converge")
        material=np.unique(np.r_[0.,fine,te])
        # Independent raw sigma reconstruction confirms mask crossings.
        crossings=[]
        def raw_sigma(t):
            z=sol.sol(t);xyz=z[1:4]
            sampled=plasma._sample_at_native(*xyz)
            if sampled is None:raise RuntimeError("unsupported stencil crossing")
            coords,primitives=sampled
            _,_,b2=cartesian_four_vectors(plasma.dump.coords,g,*coords,primitives)
            return float(magnetization(primitives[0],b2))
        for t in fine:
            if t<1e-6 or te-t<1e-6:continue
            left,right=raw_sigma(t-1e-7),raw_sigma(t+1e-7)
            crossings.append(dict(affine=t,sigma_left=left,sigma_right=right,
                                  sigma_switch=(left-1)*(right-1)<0))

        @lru_cache(maxsize=None)
        def ind(t):
            z=sol.sol(float(t));return (np.array(plasma.native_coordinates(*z[1:4]))-np.array(dump.startx))/np.array(dump.dx)-.5
        period=dump.primitives.shape[2]
        def cell_roots(a,b,spacing):
            grid=np.linspace(a,b,max(1,math.ceil((b-a)/spacing))+1)
            vals=np.asarray([ind(t) for t in grid])
            vals[:,2]=np.unwrap(vals[:,2]*2*np.pi/period)*period/(2*np.pi)
            roots=[]
            for lo,hi,v0,v1 in zip(grid[:-1],grid[1:],vals[:-1],vals[1:]):
                for axis in range(3):
                    low,high=sorted([v0[axis],v1[axis]])
                    if high==low:continue
                    for k in range(math.ceil(low),math.floor(high)+1):
                        def f(t):
                            value=ind(t)[axis]
                            if axis==2:value+=period*round((k-value)/period)
                            return value-k
                        fl,fh=f(lo),f(hi)
                        if fl==0:t=lo
                        elif fh==0:t=hi
                        elif fl*fh<0:t=brentq(f,lo,hi,xtol=1e-11)
                        else:raise RuntimeError("unbracketed stencil transition")
                        if a+1e-9<t<b-1e-9:roots.append(t)
            return sorted(set(roots))
        cell_inventory=[]
        breaks=list(material)
        for a,b in zip(material[:-1],material[1:]):
            if state((a+b)/2)[2]=="vacuum":continue
            co=cell_roots(a,b,.125);fi=cell_roots(a,b,.0625)
            if not root_sets_agree(co,fi):
                raise RuntimeError("sampled stencil roots did not converge")
            breaks.extend(fi);cell_inventory.append(dict(a=a,b=b,coarse=len(co),fine=len(fi)))
        splits=sorted(set(breaks))

        # An independent adaptive IVP along the dense geodesic. The endpoint
        # convention only excludes a negligible numerical boundary offset.
        ref=[]
        for cap,rt,at in ((.5,1e-9,1e-12),(.25,1e-10,1e-13)):
            values=np.zeros(2);nfev=0
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                for a,b in zip(material[:-1],material[1:]):
                    if state((a+b)/2)[2]=="vacuum":continue
                    eps=min(1e-9,(b-a)*1e-7)
                    def transfer(t,y):
                        j,k,_=state(min(max(t,a+eps),b-eps))
                        return [j/1e-3*np.exp(-y[1]),k]
                    result=solve_ivp(transfer,(a,b),values,method="DOP853",rtol=rt,atol=at,max_step=cap)
                    if not result.success:raise RuntimeError("unresolved reference transfer")
                    values=result.y[:,-1];nfev+=result.nfev
            ref.append(dict(cap=cap,rtol=rt,atol=at,source=values[0]*1e-3,tau=values[1],
                       nfev=nfev,warnings=[str(w.message) for w in caught]))
        # All supplied intervals, including sampled vacuum intervals, are
        # integrated. This does not prove that the sampled roots are complete.
        results=[]
        for cap in (8.,4.):
            for rt in (1e-6,1e-7):
                value=integrate_maps(lambda t:state(t)[:2],splits,max_panel=cap,rtol=rt,
                                     atol_source=1e-14,atol_tau=1e-10)
                result=asdict(value)
                result.update(cap=cap,rtol=rt,relative_I=value.source/ref[-1]["source"]-1,
                               relative_tau=value.tau/ref[-1]["tau"]-1)
                results.append(result)
        record=dict(row=row,col=col,terminal=terminal,normalized_null_max=max(null),
                    sampled_material_roots=fine,sigma_crossings=crossings,cell_inventory=cell_inventory,
                    independent_ode=ref,embedded_maps=results)
        report["rays"].append(record)
        Path(output).write_text(json.dumps(report,indent=2,allow_nan=False)+"\n",encoding="utf8")
        print(row,col,terminal,results,flush=True)
    return report


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("snapshot");p.add_argument("output")
    p.add_argument("--engine-revision",required=True)
    args=p.parse_args()
    run(args.snapshot,args.output,args.engine_revision)
