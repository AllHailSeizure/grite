"""Explicit opt-in selected/static-camera MAD whole-ray diagnostic replay.

The external snapshot must be provided locally and match the fixed SHA.
No native production transfer route is enabled. Linux fork workers share
an immutable grid; workers=1 is portable.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
import multiprocessing
from pathlib import Path
import time

import numpy as np

from grite_reference.ks.backend import native_module
from grite_reference.ks.camera import pinhole_view
from grite_reference.ks.geometry import Geometry
from grite_reference.transfer.backend import native_medium
from grite_reference.transfer.camera import (
    GOLD_HORIZON_GAP_M, far_field_observer, impact_parameter_grid,
)
from grite_reference.transfer.grmhd.hdf5 import read_dump
from grite_reference.transfer.grmhd.medium import GrmhdMedium, GrmhdPlasma
from grite_reference.transfer.integrator import launch_state
from grite_reference.transfer.units import gravitational_radius_cm_from_msun

SHA256="970c20083689e64addda326d9c6c0c7f143852779a45c0fc471fb6ffaae2fd10"
SELECTED=[(35,24),(22,24),(32,32)]
COARSE_FINE=((1e-8,8.,1e-6,8.),(5e-9,4.,1e-7,4.))
SELECTED_CONTROLS=((1e-8,8.,1e-6,2.),(5e-9,4.,1e-7,1.))+COARSE_FINE
WORK=None


def run(task):
    row,col=task
    native,nm,g,observer,xs,ys,controls,rg=WORK
    state=launch_state(observer,pinhole_view(xs[row,col],ys[row,col])).tolist()
    t0=time.monotonic()
    result=dict(row=row,col=col,results=[])
    for tol,width,rtol,step in controls:
        try:
            q=native._diagnostic_adaptive_ray(
                nm,state,g.outer_horizon()+GOLD_HORIZON_GAP_M,1000.,
                rg,227.0707e9,tol,width,rtol,1e-11,1e-13,step)
        except (ValueError,RuntimeError,OverflowError) as ex:
            q=dict(error=str(ex))
        q.update(root_tol=tol,max_panel=width,rtol=rtol,max_ode_step=step,
                 elapsed=time.monotonic()-t0)
        result["results"].append(q)
    return result


def main():
    global WORK
    parser=argparse.ArgumentParser()
    parser.add_argument("snapshot",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("--full16",action="store_true")
    parser.add_argument("--workers",type=int,default=1)
    args=parser.parse_args()
    if not 1<=args.workers<=8:
        raise ValueError("workers must be between 1 and 8")
    with args.snapshot.open("rb") as h:
        actual=hashlib.file_digest(h,"sha256").hexdigest()
    if actual!=SHA256:
        raise ValueError("snapshot SHA mismatch")
    native=native_module()
    if not hasattr(native,"_diagnostic_adaptive_ray"):
        raise RuntimeError("compile with GRITE_BUILD_FMKS_DIAGNOSTICS=ON")
    dump=read_dump(args.snapshot)
    # Local replay owns this snapshot; forbid accidental writes before the
    # native borrowed-grid view and fork workers are created.
    dump.primitives.flags.writeable=False
    g=Geometry(1.,dump.coords.a,0.)
    medium=GrmhdMedium(GrmhdPlasma(dump,g,mass_msun=6.5e9,
        m_unit_g=3.0000000000000013e25,r_high=10.000000000000002,r_low=1.,
        sigma_cut=1.,gamma_proton=5./3,gamma_electron=4./3))
    nm=native_medium(medium)
    observer=far_field_observer(g,1000.,163.,model="static")
    n=16 if args.full16 else 64
    controls=COARSE_FINE if args.full16 else SELECTED_CONTROLS
    tasks=[(i,j) for i in range(n) for j in range(n)] if args.full16 else SELECTED
    xs,ys,*_=impact_parameter_grid(n,24.,1000.)
    rg=gravitational_radius_cm_from_msun(6.5e9)
    WORK=(native,nm,g,observer,xs,ys,controls,rg)
    report=dict(scope="fixed training MAD opt-in static-camera whole-ray numerical diagnostic",
                snapshot_sha=actual,n=n,rays=[])
    def collect(results):
        for r in results:
            report["rays"].append(r)
            args.output.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
            print(r["row"],r["col"],"ok" if all("error" not in q for q in r["results"]) else "REJECT",flush=True)
    if args.workers==1:
        collect(map(run,tasks))
    else:
        with ProcessPoolExecutor(max_workers=args.workers,mp_context=multiprocessing.get_context("fork")) as pool:
            collect(pool.map(run,tasks))
    report["failed_count"]=sum(any("error" in q for q in r["results"]) for r in report["rays"])
    if args.full16 and not report["failed_count"]:
        for field in ("source","tau"):
            a,b=(np.array([r["results"][j][field] for r in report["rays"]]) for j in (0,1))
            report[field+"_L1_relative"]=float(np.sum(abs(a-b))/max(np.sum(abs(b)),1e-300))
            report[field+"_max_absolute"]=float(np.max(abs(a-b)))
            report[field+"_Linf_relative"]=float(np.max(abs(a-b))/max(np.max(abs(b)),1e-300))
        report["stop_mismatches"]=sum(r["results"][0]["stop"]!=r["results"][1]["stop"] for r in report["rays"])
    args.output.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    if report["failed_count"]:
        raise RuntimeError("diagnostic rejected one or more rays; see retained report")


if __name__=="__main__":
    main()
