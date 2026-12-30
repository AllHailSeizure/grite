"""Reproduce predeclared cold/high-harmonic diagnostic evidence for GRITE M2.

The JSON records every case and every failed quadrature variant; failures
remain open scientific gates. Do not use them to change runtime routing.
"""
import itertools
import json
import math
import sys
from pathlib import Path

import numpy as np

from faraday_cold_scaled import pair_scaled, asymptotic_scaled
from faraday_cold_scaled import E as FARADAY_E, ME as FARADAY_ME, C as FARADAY_C
from high_harmonic_bounds import (log_bounds, density_from_plasma_frequency_ratio,
                                  E, ME, C_LIGHT)
from thermal_table_reference import evaluate


def add_conditional_faraday(report):
    """Scale a converged reference at fixed theta, ratio, cosine to physical
    nu and n_e. B=30 G/ne=1 normalization is numerical only, not a claim
    of the classical susceptibility model's validity at extreme photon energy.
    """
    for example in report["sane_conditional_examples"]:
        row=next(r for r in report["faraday_high_harmonic"] if all(
            r[key]==example[key] for key in ("theta","ratio","cosine")))
        if "reference" in row and row["reference_change"]<1e-6:
            refnu=FARADAY_E*30/(2*math.pi*FARADAY_ME*FARADAY_C)*row["ratio"]
            factor=example["ne"]*refnu/example["nu"]
            rho=[factor*x for x in row["reference"]]
            example["rho_Q_V_cm-1"]=rho
            example["rho_times_slab_path"]=[x*example["slab_path_cm"] for x in rho]
        else:
            example["faraday_unresolved"]=True
    return report


def run():
    source=Path(__file__).resolve().parents[1]/"python/fixtures/faraday_contour.jsonl"
    overlap=[]
    for line in source.read_text().splitlines():
        row=json.loads(line)
        T,R,c=row["theta"],row["ratio"],row["cosine"]
        angle,cutoff=row["runs"][-1][:2]
        try:
            actual=list(pair_scaled(T,R,c,angle,cutoff)[:2])
            overlap.append(dict(theta=T, ratio=R, cosine=c, angle=angle, cutoff=cutoff,
                                scaled=actual, old=row["reference"],
                                relative_error=max(abs(a/b-1) for a,b in zip(actual,row["reference"]))))
        except (ValueError,RuntimeError,ArithmeticError,Warning) as ex:
            overlap.append(dict(theta=T,ratio=R,cosine=c,error=str(ex)))
    states=list(itertools.product([.001,.003,.006,.01,.1,1.,3.,10.],
                                  [1e6,1e8,1e10,1e12],[.1,-.5,.8,-.95]))
    # The exact signed first failing polarized SANE state and two scalar
    # failure diagnostics with pitch reconstructed from the recorded folds;
    # scalar sign was not recorded, so positive cosine is only a diagnostic.
    states += [(1.7278750522345632,1185781042.1850784,.77844022410127756),
               (.006180327,8.12e10,math.cos(math.radians(52.53))),
               (.003062376,8.36e11,math.cos(math.radians(54.56)))]
    faraday=[]
    for T,R,c in states:
        cutoff=2000. if T<=1 else (20000. if T<=3 else 100000.)
        variants=[]
        for a,t in [(.05,cutoff),(.1,cutoff),(.2,cutoff),(.1,cutoff/2),(.1,cutoff*2)]:
            try:
                result=pair_scaled(T,R,c,a,t)
                variants.append(dict(angle=a,cutoff=t,result=result))
            except (ValueError,RuntimeError,ArithmeticError,Warning) as ex:
                variants.append(dict(angle=a,cutoff=t,error=str(ex)))
        out=dict(theta=T,ratio=R,cosine=c,variants=variants)
        if all("result" in r for r in variants):
            ref=variants[-1]["result"][:2]; asym=asymptotic_scaled(T,R,c)
            out.update(reference=ref,asymptote=asym,reference_change=max(
                abs(v["result"][k]/ref[k]-1) for v in variants for k in range(2)),
                relative_error=[abs(a/b-1) for a,b in zip(asym,ref)])
        faraday.append(out)
    # Moderate, independently resolved harmonic sums. The analytic bound
    # intentionally overestimates, not a fitted approximation.
    emission=[]
    for T,R,angle in itertools.product([.05,.2,1.],[30.,100.,300.],[30.,60.,80.]):
        c=math.cos(math.radians(angle)); B=30.; ne=1.
        nu=R*E*B/(2*math.pi*ME*C_LIGHT)
        bounds=log_bounds(T,R,c,nu,ne)
        direct=[]
        for n,tail in [(64,100),(128,160)]:
            val=evaluate(T,R,angle,n,tail,B,ne)
            direct.append(dict(nodes=n,tail_theta=tail,j=val[0],alpha=val[1],
                               harmonics=val[3]))
        fine=direct[-1]
        if fine["j"]>0 and fine["alpha"]>0:
            ratios=[abs(direct[0][k]/fine[k]-1) for k in ("j","alpha")]
            margins=[b-math.log(fine[k]) for b,k in zip(bounds,("j","alpha"))]
        else:
            ratios=margins=None
        emission.append(dict(theta=T,ratio=R,angle=angle,nu=nu,ne=ne,log_bounds=bounds,
                             direct=direct,relative_change=ratios,log_margin=margins))
    # First polarized SANE failure supplies nu/nu_p but not emitted nu.
    # Conditional scale sweep: ne follows the recorded plasma-frequency ratio.
    # Uniform slab illustration at L=1e19 cm, NOT a full-ray bound.
    examples=[]
    T,R,c=states[-3]
    for nu in (1e9,230e9,1e14):
        ne=density_from_plasma_frequency_ratio(nu,1088396220.4461684)
        lb=log_bounds(T,R,c,nu,ne)
        examples.append(dict(theta=T,ratio=R,cosine=c,nu=nu,ne=ne,
            nu_over_plasma=1088396220.4461684,log_bounds=lb,slab_path_cm=1e19,
            log_slab_emission_upper=lb[0]+math.log(1e19),
            log_slab_tau_upper=lb[1]+math.log(1e19)))
    return add_conditional_faraday(dict(schema=1,scope="research diagnostics; no production routing change",
                faraday_overlap=overlap,faraday_high_harmonic=faraday,
                direct_emission=emission,sane_conditional_examples=examples))


def format_report(report):
    # One compact state per line so future scientific diffs remain readable.
    compact=lambda x: json.dumps(x,separators=(",",":"),allow_nan=False)
    fields=[]
    for key,value in report.items():
        if isinstance(value,list):
            body="[\n"+",\n".join("    "+compact(x) for x in value)+"\n  ]"
        else:
            body=compact(value)
        fields.append("  "+compact(key)+": "+body)
    return "{\n"+",\n".join(fields)+"\n}\n"


if __name__=="__main__":
    if len(sys.argv)!=2:
        raise SystemExit("Usage: python high_harmonic_diagnostics.py OUTPUT.json")
    out=run()
    Path(sys.argv[1]).write_text(format_report(out),encoding="utf-8")
    print("overlap",len(out["faraday_overlap"]),"high harmonic",len(out["faraday_high_harmonic"]),
          "emission",len(out["direct_emission"]))
