"""M2 representative actual-SANE-path diagnostics, NOT a transfer renderer.

The exact original HDF5 is checked before use. We compute independent dense
Cartesian Kerr-Schild Hamiltonian rays and physical GRMHD states, and
sample pointwise coefficient bounds along those rays. No production
guard is disabled, no coefficients returned to the image solver, and no
unsupported state is assigned a value. The quadratures of pointwise
bounds are diagnostics, NOT certified interval/path/image bounds:
discontinuous state/magnetization classifications, interpolation errors,
geodesic error and unresolved contributions remain explicit.

Usage: PYTHONPATH=validation/python python validation/tools/sane_path_diagnostics.py ORIGINAL.h5 report.json
Optional h5py, SciPy, NumPy reference packages; original snapshot not in Git.
"""
import argparse
from collections import defaultdict
import gzip
import hashlib
import itertools
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from grite_reference.bl.observer.observer import Event
from grite_reference.ks.camera import CartesianObserver,pinhole_view
from grite_reference.ks.geometry import Geometry,kerr_radius,metric,inverse_metric
from grite_reference.ks.integrator import hamiltonian_rhs
from grite_reference.transfer.grmhd import read_dump,GrmhdPlasma
from grite_reference.transfer.grmhd.plasma import (cartesian_four_vectors,magnetization,
    plasma_beta,temperature_ratio,electron_theta)
from grite_reference.transfer.grmhd.medium import _normalize_timelike,_project_orthogonal
from grite_reference.transfer.synchrotron import cyclotron_frequency_hz
from grite_reference.transfer.thermal_table import thermal_fit_status
from high_harmonic_bounds import log_bounds,E,ME,C_LIGHT,H
from faraday_cold_scaled import (pair_scaled,asymptotic_scaled,E as FE,ME as FME,C as FC)

SHA="c2d1dfdc8c92320ec77d22953f55c2b5d71b685496f5199c73a1280f20a0d537"
NU_OBS=230e9; CAMERA_R=10000.; FOV=44.17; MASS=6.2e9; MUNIT=1.672e26
# Mean image intensity scale from independently matched prior ipole SANE
# reference, not a specific pixel or an acceptance threshold.
I_SCALE=.47999831859282144e-23/(160e-6*math.pi/(180*3600))**2
CAPS=[8.,4.,2.,1.,.5]
RAYS=[(f"2x2_{row}_{col}",(-1 if col==0 else 1)*FOV/4,
       (1 if row==0 else -1)*FOV/4) for row,col in itertools.product(range(2),repeat=2)]
RAYS += [("center",0.,0.),("east4",4.,0.),("west4",-4.,0.),
         ("north4",0.,4.),("south4",0.,-4.)]


def digest(path):
    with Path(path).open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def geometry_trace(geometry,camera,alpha,beta,rtol,atol,maxstep,r_emit,r_stop):
    event=camera.event
    direction=pinhole_view(alpha/CAMERA_R,beta/CAMERA_R)
    launch=camera.launch(direction)
    y0=np.asarray([event.T,event.x,event.y,event.z,*launch.p_cov])
    def rhs(lam,y):
        return -np.asarray(hamiltonian_rhs(geometry,*y[1:]))
    def event_fn(radius,direction,terminal):
        def e(lam,y):
            return kerr_radius(*y[1:4],geometry.a)-radius
        e.direction=direction
        e.terminal=terminal
        return e
    ev=[event_fn(r_stop,-1,True),event_fn(CAMERA_R+.01,1,True),event_fn(r_emit,0,False)]
    sol=solve_ivp(rhs,(0.,4*CAMERA_R),y0,method="DOP853",rtol=rtol,atol=atol,
                  max_step=maxstep,dense_output=True,events=ev)
    if not sol.success or sum(len(x) for x in sol.t_events[:2])!=1:
        raise RuntimeError(f"unresolved path: {sol.message}; events {[list(x) for x in sol.t_events]}")
    terminal="capture" if len(sol.t_events[0]) else "escape"
    crossings=sol.t_events[2]
    expected=1 if terminal=="capture" else 2
    if len(crossings)!=expected:
        raise RuntimeError(f"unexpected emitting boundary roots: {list(crossings)}")
    lo=float(crossings[0]);hi=float(sol.t[-1] if terminal=="capture" else crossings[-1])
    if hi<=lo:
        raise RuntimeError("invalid in-medium interval")
    # Max normalized null residual, evaluated over all accepted endpoints.
    null=[]
    for y in sol.y.T:
        ginv=inverse_metric(geometry,*y[1:4]);p=y[4:8]
        mat=np.outer(p,p)*ginv
        null.append(abs(float(mat.sum()))/max(float(abs(mat).sum()),1e-300))
    bounds=np.unique(np.r_[lo,sol.t[(sol.t>lo)&(sol.t<hi)],hi])
    record=dict(stop=terminal,rtol=rtol,atol=atol,max_step=maxstep,
        nfev=sol.nfev,steps=len(sol.t)-1,lam_end=sol.t[-1],emitting_interval=[lo,hi],
        emitting_affine_length=hi-lo,roots=list(crossings),
        minimum_radius_endpoints=min(kerr_radius(*y[1:4],geometry.a) for y in sol.y.T),
        max_normalized_null_residual=max(null))
    return sol,bounds,record


def state_at(plasma,y):
    x,yy,z=y[1:4];p=y[4:8];geom=plasma.geometry
    sampled=plasma._sample_at_native(x,yy,z)
    if sampled is None:
        return {"class":"no_native_sample"}
    native,prims=sampled
    rho,uu=map(float,prims[:2])
    if rho<=0 or uu<=0 or not np.all(np.isfinite(prims)):
        return {"class":"invalid_primitives"}
    try:
        u,b,b2=cartesian_four_vectors(plasma.dump.coords,geom,*native,prims)
        u=_normalize_timelike(geom,x,yy,z,u)
        b=_project_orthogonal(geom,x,yy,z,b,u)
        sigma=magnetization(rho,b2)
        omega=-float(p@u)
    except (ValueError,RuntimeError,np.linalg.LinAlgError) as ex:
        return {"class":"fluid_reconstruction_failure","error":str(ex)}
    if not math.isfinite(omega) or omega<=0:
        return {"class":"invalid_frequency"}
    if sigma>plasma.sigma_cut:
        return {"class":"declared_sigma_mask","omega":omega,"sigma":sigma}
    ne=plasma.units.electron_density(rho)
    ratio=temperature_ratio(plasma_beta(uu,b2,plasma.dump.gamma),plasma.r_high,plasma.r_low)
    theta=electron_theta(uu,rho,ratio,plasma.gamma_proton,gamma_electron=plasma.gamma_electron)
    b=b*plasma.units.b_unit
    norm=float(b@metric(geom,x,yy,z)@b)
    if not math.isfinite(norm) or norm<0:
        return {"class":"invalid_magnetic_norm","omega":omega}
    if norm==0:
        return {"class":"zero_magnetic_field" if np.all(b==0) else "unresolved_null_field","omega":omega}
    B=math.sqrt(norm);nu=NU_OBS*omega;c=float(p@b)/(omega*B)
    if not all(math.isfinite(v) for v in [theta,nu,ne,B,c]) or abs(c)>1 or theta<=0 or ne<=0:
        return {"class":"invalid_plasma_state","omega":omega}
    s=math.sqrt((1-c)*(1+c));R=nu/cyclotron_frequency_hz(B)
    plasma_ratio=nu/(math.sqrt(ne)*E/math.sqrt(math.pi*ME))
    X=4.5*R/(s*theta*theta) if s else None
    flags=[]
    if theta<3: flags.append("cold_theta")
    if theta>100: flags.append("hot_theta")
    if R<100: flags.append("low_harmonic")
    if R>1e6: flags.append("high_harmonic")
    if s<.3: flags.append("axis_pitch")
    if plasma_ratio<100: flags.append("weak_dispersion_failed")
    if X is not None and X<20: flags.append("low_X")
    scalar=thermal_fit_status(theta,R,s)
    if scalar=="cold_risk": flags.append("strict_scalar_cold_risk")
    if scalar=="unsupported_angle": flags.append("strict_scalar_angle")
    return dict(**{"class":"off_domain" if flags else "admitted_provisional"},
                flags=flags,theta=theta,ratio=R,cosine=c,sine=s,X=X,
                nu=nu,ne=ne,B=B,nu_over_plasma=plasma_ratio,omega=omega,sigma=sigma,
                r=kerr_radius(x,yy,z,geom.a),scalar_status=scalar)


def high_asymptote_eligible(s):
    # Only the sampled high-harmonic study's approximate range, preserving
    # near-axis, low-X, and weak dispersion guards. No uniform proof.
    return (.001<=s["theta"]<=10 and 1e6<=s["ratio"]<=1e12 and
            .1<=abs(s["cosine"])<=.95 and s["sine"]>=.3 and s["X"]>=20 and
            s["nu_over_plasma"]>=100 and H*s["nu"]<=.001*s["theta"]*ME*C_LIGHT**2)


def faraday_abs(s,asym=True):
    T,R,c,nu,ne=(s[k] for k in ("theta","ratio","cosine","nu","ne"))
    ref=asymptotic_scaled(T,R,c) if asym else pair_scaled(T,R,c,.1,40000)[:2]
    scale=ne*(FE*30/(2*math.pi*FME*FC)*R)/nu
    return [float(v*scale) for v in ref]


def tally():
    return dict(count=0,affine_length=0.,comoving_length_cm=0.,
                unknown_comoving_affine=0.)


def add(table,key,s,width,rg):
    t=table[key];t["count"]+=1;t["affine_length"]+=width
    if "omega" in s:
        t["comoving_length_cm"]+=width*rg*s["omega"]
    else:
        t["unknown_comoving_affine"]+=width


def semilogs():
    return {"log_j_obs_ds":None,"log_alpha_ds":None}


def logadd(old,x):
    return float(x) if old is None else float(np.logaddexp(old,x))


def add_bound(bucket,logs,dl,omega):
    lds=math.log(dl)
    bucket["log_j_obs_ds"]=logadd(bucket["log_j_obs_ds"],logs[0]+lds-3*math.log(omega))
    bucket["log_alpha_ds"]=logadd(bucket["log_alpha_ds"],logs[1]+lds)


def extrema_update(d,s):
    for k in ("theta","ratio","nu","ne","B","cosine","r","sigma"):
        v=s[k]
        old=d.setdefault(k,[v,v]);old[0]=min(old[0],v);old[1]=max(old[1],v)


def diagnostic(plasma,sol,bounds,cap,collect_raw=False,inner_cap=None):
    rg=plasma.units.r_g_cm
    counts=defaultdict(tally);flags=defaultdict(tally)
    bounded=semilogs();candidate=semilogs()
    rho_integral=[0.,0.];rho_signed_V=0.;extrema={};raw=[];top_q=[];top_v=[];max_j=[];missing_examples=[]
    for a,b in zip(bounds[:-1],bounds[1:]):
        local_cap=cap
        if inner_cap is not None:
            # Targeted follow-up only: choose smaller cap if any dense
            # endpoint/midpoint radius is below 50M. Not interval enclosure.
            radii=[kerr_radius(*y[1:4],plasma.geometry.a)
                   for y in sol.sol([a,(a+b)/2,b]).T]
            if min(radii)<50.:
                local_cap=min(cap,inner_cap)
        n=max(1,math.ceil((b-a)/local_cap))
        width=(b-a)/n
        times=a+width*(np.arange(n)+.5)
        states=sol.sol(times).T
        for lam,y in zip(times,states):
            s=state_at(plasma,y);cls=s["class"]
            add(counts,cls,s,width,rg)
            if cls not in ("admitted_provisional","off_domain"):
                if cls not in ("declared_sigma_mask","zero_magnetic_field") and len(missing_examples)<8:
                    missing_examples.append(dict(lambda_M=float(lam),**s))
                if collect_raw:
                    raw.append(dict(lambda_M=float(lam),affine_width_M=width,**s))
                continue
            for flag in s["flags"]:
                add(flags,flag,s,width,rg)
            if cls=="off_domain":
                extrema_update(extrema,s)
                dl=width*rg*s["omega"]
                try:
                    logs=log_bounds(s["theta"],s["ratio"],s["cosine"],s["nu"],s["ne"])
                except ValueError as ex:
                    add(counts,"off_domain_bound_missing",s,width,rg);s["bound_error"]=str(ex)
                    if len(missing_examples)<8:
                        missing_examples.append(dict(lambda_M=float(lam),**s))
                else:
                    add(counts,"off_domain_point_bound",s,width,rg)
                    add_bound(bounded,logs,dl,s["omega"])
                    s["log_j_obs_interval_bound"]=logs[0]+math.log(dl)-3*math.log(s["omega"])
                    s["log_alpha_interval_bound"]=logs[1]+math.log(dl)
                    max_j.append(dict(lambda_M=float(lam),width_M=width,**s))
                    if s["log_j_obs_interval_bound"]>math.log(I_SCALE):
                        add(counts,"off_domain_interval_bound_exceeds_mean_I",s,width,rg)
                    if s["log_alpha_interval_bound"]>0:
                        add(counts,"off_domain_interval_bound_tau_exceeds_one",s,width,rg)
                    # Constraining candidate subset specifically to the high
                    # harmonic research range; axis and low-X never waived.
                    if high_asymptote_eligible(s):
                        add(counts,"candidate_high_harmonic_point_bound",s,width,rg)
                        add_bound(candidate,logs,dl,s["omega"])
                        rho=faraday_abs(s)
                        contrib=[abs(x)*dl for x in rho]
                        rho_integral=[x+y for x,y in zip(rho_integral,contrib)]
                        # Signed V depth is a scalar bookkeeping diagnostic.
                        # Q conversion lives in a rotating projected-field basis;
                        # its local signed sum is not a net screen conversion.
                        rho_signed_V+=rho[1]*dl
                        s.update(rho_asymptote_cm1=rho,rho_interval_abs=contrib)
                        t=dict(lambda_M=float(lam),width_M=width,**s)
                        top_q.append(t);top_v.append(t)
                    else:
                        add(counts,"off_domain_faraday_unresolved_despite_point_bound",s,width,rg)
            if collect_raw:
                raw.append(dict(lambda_M=float(lam),affine_width_M=width,**s))
    report=dict(sample_cap_M=cap,inner_sample_cap_M=inner_cap,counts=dict(counts),off_domain_flags=dict(flags),
                off_domain_extrema=extrema,sampled_all_available_point_bounds=bounded,
                sampled_candidate_high_harmonic_point_bounds=candidate,
                sampled_candidate_abs_faraday_asymptote=rho_integral,
                sampled_candidate_signed_rho_V_asymptote=rho_signed_V,
                largest_point_bound_examples=sorted(max_j,key=lambda x:x["log_j_obs_interval_bound"],reverse=True)[:3],
                top_faraday_Q=sorted(top_q,key=lambda x:x["rho_interval_abs"][0],reverse=True)[:3],
                top_faraday_V=sorted(top_v,key=lambda x:x["rho_interval_abs"][1],reverse=True)[:3],
                unresolved_examples=missing_examples)
    if collect_raw:
        return report,raw
    return report


def direct_checks(report):
    seen=set();out=[]
    for s in report["top_faraday_Q"]+report["top_faraday_V"]:
        key=s["lambda_M"]
        if key in seen: continue
        seen.add(key)
        T,R,c,nu,ne=(s[k] for k in ("theta","ratio","cosine","nu","ne"))
        scale=ne*(FE*30/(2*math.pi*FME*FC)*R)/nu
        variants=[]
        cutoff=2000. if T<=1 else (20000. if T<=3 else 100000.)
        for a,h in [(.05,cutoff),(.1,cutoff),(.2,cutoff),(.1,cutoff/2),(.1,cutoff*2)]:
            try:
                v=pair_scaled(T,R,c,a,h)
                variants.append(dict(angle=a,cutoff=h,rho=[float(x*scale) for x in v[:2]]))
            except (ValueError,RuntimeError,ArithmeticError,Warning) as ex:
                variants.append(dict(angle=a,cutoff=h,error=str(ex)))
        row=dict(lambda_M=key,theta=T,ratio=R,cosine=c,nu=nu,ne=ne,variants=variants)
        if all("rho" in v for v in variants):
            ref=variants[-1]["rho"]
            row.update(reference=ref,reference_change=max(abs(v["rho"][i]/ref[i]-1)
                       for v in variants for i in range(2)),
                       asymptote_relative_error=[abs(x/y-1) for x,y in zip(s["rho_asymptote_cm1"],ref)])
        out.append(row)
    return out


def run(path,report_path,raw_path=None):
    path=Path(path)
    if path.stat().st_size!=302010648 or digest(path)!=SHA:
        raise ValueError("not the exact original SANE HDF5")
    dump=read_dump(path);g=Geometry(1.,.9375)
    if dump.primitives.shape!=(288,128,128,8) or dump.coords.a!=.9375:
        raise ValueError("incorrect SANE geometry")
    plasma=GrmhdPlasma(dump,g,mass_msun=MASS,m_unit_g=MUNIT,r_high=3.,r_low=3.,sigma_cut=1.)
    cam=CartesianObserver.from_bl(Event(1.,.9375,CAMERA_R,math.radians(163.),0.,0.),model="static")
    result=dict(scope="actual SANE pointwise path diagnostics, no transfer image or interval certificate",
                snapshot_sha256=SHA,source_bytes=path.stat().st_size,grid_shape=list(dump.primitives.shape),
                native_base_revision="abba6eebea56451e3ab0fb37b8f99a6f976abc1f",
                reference_intensity_scale_cgs=I_SCALE,camera=dict(radius_M=CAMERA_R,theta_deg=163.,
                    fov_M=FOV,nu_obs_hz=NU_OBS,mass_msun=MASS,m_unit_g=MUNIT,Rhigh=3,Rlow=3,sigma_cut=1.,
                    r_g_cm=plasma.units.r_g_cm,r_emit=dump.r_out,r_stop=g.outer_horizon()+1e-4),
                rays=[])
    import contextlib
    rawctx=gzip.open(raw_path,"wt",encoding="utf-8") if raw_path else contextlib.nullcontext(None)
    with rawctx as output:
        for name,x,y in RAYS:
            sol,bounds,geom=geometry_trace(g,cam,x,y,1e-10,1e-12,8.,dump.r_out,g.outer_horizon()+1e-4)
            ray=dict(name=name,alpha_M=x,beta_M=y,geometry=geom,studies=[])
            for cap in CAPS:
                if cap==CAPS[-1]:
                    r,raw=diagnostic(plasma,sol,bounds,cap,collect_raw=True)
                    if output:
                        for s in raw:
                            output.write(json.dumps(dict(ray=name,**s),allow_nan=False)+"\n")
                    r["direct_faraday_checks"]=direct_checks(r)
                else:
                    r=diagnostic(plasma,sol,bounds,cap)
                ray["studies"].append(r)
                print(name,cap,r["counts"].get("off_domain",{}).get("count",0),flush=True)
            if name in ("2x2_0_0","center"):
                sol2,bounds2,geom2=geometry_trace(g,cam,x,y,1e-12,1e-14,4.,dump.r_out,g.outer_horizon()+1e-4)
                ray["tight_geometry"]=geom2
                ray["tight_geometry_fine_sample"]=diagnostic(plasma,sol2,bounds2,.5)
            result["rays"].append(ray)
            Path(report_path).write_text(json.dumps(result,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    return result


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("original_hdf5");p.add_argument("report_json");p.add_argument("--raw-gzip")
    a=p.parse_args();run(a.original_hdf5,a.report_json,a.raw_gzip)
