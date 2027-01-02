"""Explicit opt-in selected/static-camera MAD whole-ray diagnostic replay.

The external snapshot must be provided locally and match the fixed SHA.
No native production transfer route is enabled. Linux fork workers share
an immutable grid; workers=1 is portable.
"""
import argparse
from collections import deque
from concurrent.futures import ProcessPoolExecutor
from contextlib import closing
from itertools import islice
import hashlib
import json
import multiprocessing
import os
import platform
import sys
from importlib.metadata import version
from pathlib import Path
import time

import numpy as np

from fmks_replay_checkpoint import Journal, file_sha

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


def bounded_ordered_results(pool, tasks, workers):
    """Keep at most one submitted ray per worker, in journal order.

    Refill only after the caller accepts the yielded result and requests
    another. On rejection, close the iterator to cancel pending futures;
    already-running rays may finish, but no subsequent batch is queued.
    """
    tasks = iter(tasks)
    pending = deque()
    try:
        for task in islice(tasks, workers):
            pending.append(pool.submit(run, task))
        while pending:
            yield pending.popleft().result()
            for task in islice(tasks, 1):
                pending.append(pool.submit(run, task))
    finally:
        for future in pending:
            future.cancel()


def manifest(native, actual, n, tasks, controls, workers):
    root=Path(__file__).resolve().parents[1] / "python" / "grite_reference"
    sources={p.relative_to(root).as_posix():file_sha(p)
             for p in sorted(root.rglob("*.py"))}
    # Refuse a different import tree rather than hashing unrelated sources.
    import grite_reference
    if Path(grite_reference.__file__).resolve().parent != root:
        raise ValueError("checkpoint requires the reference source checkout")
    return dict(schema=1, snapshot_sha=actual,n=n,
                tasks=[list(t) for t in tasks],
                controls=[list(c) for c in controls],workers=workers,
                recipe_sha=file_sha(__file__),
                journal_sha=file_sha(Path(__file__).with_name("fmks_replay_checkpoint.py")),
                reference_sources=sources,native_sha=file_sha(native.__file__),
                python=dict(version=sys.version,executable_sha=file_sha(sys.executable)),
                platform=dict(system=platform.system(),machine=platform.machine(),
                              release=platform.release(),processor=platform.processor()),
                dependencies={name:version(name) for name in ("numpy","scipy","h5py")})


def write_report(path, report, *, atomic=False):
    raw=json.dumps(report,indent=2,allow_nan=False)+"\n"
    if not atomic:
        path.write_text(raw)
        return
    # The report is a disposable view; the journal is the authoritative store.
    import tempfile
    with tempfile.NamedTemporaryFile(mode="w",encoding="utf-8",dir=path.parent,
                                     delete=False) as f:
        pending=Path(f.name)
        f.write(raw)
        f.flush()
        os.fsync(f.fileno())
    try:
        os.replace(pending,path)
    finally:
        pending.unlink(missing_ok=True)


def main():
    global WORK
    parser=argparse.ArgumentParser()
    parser.add_argument("snapshot",type=Path)
    parser.add_argument("output",type=Path)
    grid = parser.add_mutually_exclusive_group()
    grid.add_argument("--full16",action="store_true")
    grid.add_argument("--full128",action="store_true",
                      help="fixed MAD 05500 uniform 128-grid; requires a bounded checkpoint invocation")
    parser.add_argument("--workers",type=int,default=1)
    parser.add_argument("--checkpoint-dir",type=Path)
    parser.add_argument("--resume",action="store_true")
    parser.add_argument("--limit-rays",type=int,
                        help="stop after this many new committed rays (checkpoint mode only)")
    args=parser.parse_args()
    if args.full128 and (args.checkpoint_dir is None or args.limit_rays is None):
        parser.error("--full128 requires --checkpoint-dir and --limit-rays")
    if (args.resume or args.limit_rays is not None) and args.checkpoint_dir is None:
        parser.error("--resume and --limit-rays require --checkpoint-dir")
    if args.limit_rays is not None and args.limit_rays < 1:
        parser.error("--limit-rays must be positive")
    if args.checkpoint_dir is not None and args.output.resolve().is_relative_to(args.checkpoint_dir.resolve()):
        parser.error("output report must be outside checkpoint directory")
    if args.output.resolve()==args.snapshot.resolve() or (
            args.output.exists() and args.snapshot.exists()
            and args.output.samefile(args.snapshot)):
        parser.error("output must not overwrite snapshot")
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
    full_grid=args.full16 or args.full128
    n=128 if args.full128 else 16 if args.full16 else 64
    controls=COARSE_FINE if full_grid else SELECTED_CONTROLS
    tasks=[(i,j) for i in range(n) for j in range(n)] if full_grid else SELECTED
    xs,ys,*_=impact_parameter_grid(n,24.,1000.)
    rg=gravitational_radius_cm_from_msun(6.5e9)
    WORK=(native,nm,g,observer,xs,ys,controls,rg)
    report=dict(scope="fixed training MAD opt-in static-camera whole-ray numerical diagnostic",
                snapshot_sha=actual,n=n,rays=[])
    def collect(results,journal=None):
        for r in results:
            ok=all("error" not in q for q in r["results"])
            if journal is not None:
                if not ok:
                    report["rejected_ray"]=r
                    report["failed_count"]=1
                    report["complete"]=False
                    write_report(args.output,report,atomic=True)
                    raise RuntimeError("diagnostic rejected a ray; checkpoint prefix retained")
                journal.append(r)
            report["rays"].append(r)
            if journal is None:
                write_report(args.output,report)
            print(r["row"],r["col"],"ok" if ok else "REJECT",flush=True)

    def execute(remaining,journal=None):
        if args.workers==1:
            collect(map(run,remaining),journal)
        else:
            with ProcessPoolExecutor(max_workers=args.workers,mp_context=multiprocessing.get_context("fork")) as pool:
                with closing(bounded_ordered_results(pool,remaining,args.workers)) as results:
                    collect(results,journal)

    if args.checkpoint_dir is None:
        execute(tasks)
    else:
        identity=manifest(native,actual,n,tasks,controls,args.workers)
        with Journal(args.checkpoint_dir,identity,tasks,controls).open(resume=args.resume) as journal:
            report["rays"]=list(journal.rays)
            remaining=tasks[len(journal.rays):]
            if args.limit_rays is not None:
                remaining=remaining[:args.limit_rays]
            execute(remaining,journal)
            report["complete"]=len(journal.rays)==len(tasks)
            report["committed_count"]=len(journal.rays)
            if not report["complete"]:
                write_report(args.output,report,atomic=True)
                raise SystemExit(4)
    report["failed_count"]=sum(any("error" in q for q in r["results"]) for r in report["rays"])
    if full_grid and not report["failed_count"]:
        for field in ("source","tau"):
            a,b=(np.array([r["results"][j][field] for r in report["rays"]]) for j in (0,1))
            report[field+"_L1_relative"]=float(np.sum(abs(a-b))/max(np.sum(abs(b)),1e-300))
            report[field+"_max_absolute"]=float(np.max(abs(a-b)))
            report[field+"_Linf_relative"]=float(np.max(abs(a-b))/max(np.max(abs(b)),1e-300))
        report["stop_mismatches"]=sum(r["results"][0]["stop"]!=r["results"][1]["stop"] for r in report["rays"])
    write_report(args.output,report,atomic=args.checkpoint_dir is not None)
    if report["failed_count"]:
        raise RuntimeError("diagnostic rejected one or more rays; see retained report")


if __name__=="__main__":
    main()
