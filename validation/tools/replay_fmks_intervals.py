"""Opt-in bounded FMKS interval replay of the exact external MAD snapshot.

No external bytes are bundled/fetched: provide a local trusted snapshot.
This reports unresolved branches and panels rather than treating them as
empty. It does not run native transfer or claim observational accuracy.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from grite_reference.ks.backend import native_module
from grite_reference.ks.camera import pinhole_view
from grite_reference.ks.geometry import Geometry, kerr_radius
from grite_reference.ks.integrator import hamiltonian_rhs
from grite_reference.transfer.backend import native_medium
from grite_reference.transfer.camera import (
    GOLD_HORIZON_GAP_M, far_field_observer, impact_parameter_grid,
)
from grite_reference.transfer.grmhd.hdf5 import read_dump
from grite_reference.transfer.grmhd.medium import GrmhdMedium, GrmhdPlasma
from grite_reference.transfer.integrator import launch_state

SHA256="970c20083689e64addda326d9c6c0c7f143852779a45c0fc471fb6ffaae2fd10"


def run(dump, ray):
    native=native_module()
    if not hasattr(native,"_diagnostic_grid_transitions"):
        raise RuntimeError("build with GRITE_BUILD_FMKS_DIAGNOSTICS=ON")
    g=Geometry(1.,float(dump.coords.a),0.)
    medium=GrmhdMedium(GrmhdPlasma(dump,g,mass_msun=6.5e9,
        m_unit_g=3.0000000000000013e25,r_high=10.000000000000002,r_low=1.,
        sigma_cut=1.,gamma_proton=5./3,gamma_electron=4./3))
    nm=native_medium(medium)
    obs=far_field_observer(g,1000.,163.)
    xs,ys,*_=impact_parameter_grid(64,24.,1000.)
    start=launch_state(obs,pinhole_view(xs[ray],ys[ray]))
    def rhs(_,z):
        return -np.asarray(hamiltonian_rhs(g,*z[1:]))
    def cap(_,z):
        return kerr_radius(*z[1:4],g.a)-(g.outer_horizon()+GOLD_HORIZON_GAP_M)
    def esc(_,z):
        return kerr_radius(*z[1:4],g.a)-1000.
    cap.terminal=True;cap.direction=-1
    esc.terminal=True;esc.direction=1
    sol=solve_ivp(rhs,(0,4000),start,rtol=1e-11,atol=1e-13,max_step=2.,
                  dense_output=True,events=(cap,esc),method="DOP853")
    if not sol.success or sol.status!=1:
        raise RuntimeError("independent dense trajectory did not terminate correctly")
    hits=[];unresolved=[];sigma_windows=[];sigma_unresolved=[]
    grid_evals=sigma_evals=0
    for n,seg in enumerate(sol.sol.interpolants):
        end=min(seg.t,sol.t[-1])
        if end<=seg.t_old:
            continue
        dt=seg.t-seg.t_old
        limit=min(1.,math.nextafter((end-seg.t_old)/dt,math.inf))
        tol=min(2**-24,1e-8/dt)
        origin=seg.y_old[1:4]
        f=seg.F[:,1:4]
        grid=native._diagnostic_grid_transitions(nm,origin,f,limit,tol)
        grid_evals+=grid["evaluations"]
        cuts={0.,limit}
        for h in grid["hits"]:
            cuts.update((h["lo"],h["hi"]))
            hits.append(dict(h, segment=n))
        for lo,hi in grid["unresolved"]:
            cuts.update((lo,hi));unresolved.append(dict(segment=n,lo=lo,hi=hi))
        def sigma(lo,hi,depth=0):
            nonlocal sigma_evals
            sigma_evals+=1
            if sigma_evals>250000:
                raise RuntimeError("sigma replay global work limit")
            try:
                q=native._diagnostic_sigma_bounds(nm,origin,f,lo,hi,True)
                if q["outside"] or q["value"][0]>0 or q["value"][1]<0:
                    return
                valid=True
            except ValueError:
                valid=False
            if hi-lo<=tol or depth>=48:
                target=sigma_windows if valid and hi-lo<=tol else sigma_unresolved
                target.append(dict(segment=n,lo=lo,hi=hi))
                return
            mid=lo+.5*(hi-lo)
            if not lo<mid<hi:
                sigma_unresolved.append(dict(segment=n,lo=lo,hi=hi))
                return
            sigma(lo,mid,depth+1);sigma(mid,hi,depth+1)
        # Preserve unresolved branch intervals in both inventories.
        for lo,hi in zip(sorted(cuts)[:-1],sorted(cuts)[1:]):
            sigma(lo,hi)
    return dict(ray=list(ray),terminal=float(sol.t[-1]),segments=len(sol.sol.interpolants),
                grid_evals=grid_evals,sigma_evals=sigma_evals,hits=hits,
                grid_unresolved=unresolved,sigma_windows=sigma_windows,
                sigma_unresolved=sigma_unresolved)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("snapshot",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("--ray",nargs=2,type=int,action="append")
    args=parser.parse_args()
    with args.snapshot.open("rb") as handle:
        actual=hashlib.file_digest(handle,"sha256").hexdigest()
    if actual!=SHA256:
        raise ValueError("snapshot hash does not match fixed diagnostic input")
    rays=args.ray or [(35,24),(22,24),(32,32)]
    if any(not (0<=i<64 and 0<=j<64) for i,j in rays):
        raise ValueError("ray index must be inside fixed 64x64 camera")
    dump=read_dump(args.snapshot)
    out=dict(scope="bounded represented-dense-path interval diagnostic, not a native routing certificate",
             snapshot_sha256=actual,
             ray_results=[run(dump,tuple(ray)) for ray in rays])
    args.output.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
