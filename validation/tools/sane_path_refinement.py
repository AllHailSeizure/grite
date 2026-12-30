"""Targeted mesh continuation for the two observed narrow-contribution rays."""
import argparse
import json
import math
from pathlib import Path

from sane_path_diagnostics import (SHA,digest,read_dump,Geometry,GrmhdPlasma,MASS,MUNIT,
    CartesianObserver,Event,CAMERA_R,RAYS,geometry_trace,diagnostic,direct_checks)


def run(path,report):
    path=Path(path)
    if path.stat().st_size!=302010648 or digest(path)!=SHA:
        raise ValueError("not the exact original SANE HDF5")
    dump=read_dump(path);g=Geometry(1.,.9375)
    plasma=GrmhdPlasma(dump,g,mass_msun=MASS,m_unit_g=MUNIT,r_high=3.,r_low=3.,sigma_cut=1.)
    cam=CartesianObserver.from_bl(Event(1.,.9375,CAMERA_R,math.radians(163.),0.,0.),model="static")
    out=dict(scope="targeted follow-up triggered by failed 1M->.5M sample convergence; no image or interval certificate",rays=[])
    for name,x,y in RAYS:
        if name not in ("2x2_1_0","2x2_1_1"): continue
        sol,bounds,geom=geometry_trace(g,cam,x,y,1e-10,1e-12,8.,dump.r_out,g.outer_horizon()+1e-4)
        ray=dict(name=name,geometry=geom,studies=[])
        for inner in (None,.125,.0625,.03125):
            result=diagnostic(plasma,sol,bounds,.25,inner_cap=inner)
            if inner==.03125:
                result["direct_faraday_checks"]=direct_checks(result)
            ray["studies"].append(result)
            print(name,inner,result["sampled_candidate_abs_faraday_asymptote"],result["sampled_candidate_signed_rho_V_asymptote"],flush=True)
        sol2,bounds2,geom2=geometry_trace(g,cam,x,y,1e-12,1e-14,4.,dump.r_out,g.outer_horizon()+1e-4)
        result=diagnostic(plasma,sol2,bounds2,.25,inner_cap=.03125)
        ray["tight_geometry"]=geom2
        ray["tight_geometry_refined"]=result
        out["rays"].append(ray)
        Path(report).write_text(json.dumps(out,indent=2,allow_nan=False)+"\n",encoding="utf-8")
        print(name,"tight",result["sampled_candidate_abs_faraday_asymptote"],result["sampled_candidate_signed_rho_V_asymptote"],flush=True)
    return out


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("original_hdf5");p.add_argument("report_json")
    a=p.parse_args();run(a.original_hdf5,a.report_json)
