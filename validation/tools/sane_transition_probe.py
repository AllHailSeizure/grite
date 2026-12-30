"""Resolve sampled eligibility transitions on two SANE pericenter windows (research only)."""
import argparse
import json,math
from pathlib import Path
import numpy as np
from sane_path_diagnostics import (SHA,digest,read_dump,Geometry,GrmhdPlasma,MASS,MUNIT,
    CartesianObserver,Event,CAMERA_R,RAYS,geometry_trace,state_at,high_asymptote_eligible,
    faraday_abs,log_bounds)
from numpy.polynomial.legendre import leggauss

def run(source, report):
    source=Path(source)
    if source.stat().st_size!=302010648 or digest(source)!=SHA:
        raise ValueError("not the exact original SANE HDF5")
    dump=read_dump(source);g=Geometry(1.,.9375)
    plasma=GrmhdPlasma(dump,g,mass_msun=MASS,m_unit_g=MUNIT,r_high=3.,r_low=3.,sigma_cut=1.)
    cam=CartesianObserver.from_bl(Event(1.,.9375,CAMERA_R,math.radians(163.),0.,0.),model="static")
    lo,hi=10000.,10009.
    out={"scope":"targeted sampled class-boundary resolution; not interval certificate","snapshot_sha256":SHA,"window_M":[lo,hi],"rays":[]}
    for name,x,y in RAYS:
        if name not in ("2x2_1_0","2x2_1_1"):continue
        sol,bounds,geom=geometry_trace(g,cam,x,y,1e-12,1e-14,4.,dump.r_out,g.outer_horizon()+1e-4)
        assert geom["emitting_interval"][0]<lo<hi<geom["emitting_interval"][1]
        cache={}
        def evaluate(t):
            t=float(t)
            if t not in cache:
                s=state_at(plasma,sol.sol(t))
                eligible=s["class"]=="off_domain" and high_asymptote_eligible(s)
                if eligible:
                    try: log_bounds(s["theta"],s["ratio"],s["cosine"],s["nu"],s["ne"])
                    except ValueError: eligible=False
                if eligible:
                    q,v=faraday_abs(s)
                    scale=plasma.units.r_g_cm*s["omega"]; values=np.array([1.,abs(q)*scale,abs(v)*scale,v*scale])
                else: values=np.zeros(4)
                cache[t]=(bool(eligible),values)
            return cache[t]
        ray={"name":name,"geometry":geom,"meshes":[]}
        for cap in (.01,.005,.0025,.00125):
            nodes=lo+cap*np.arange(round((hi-lo)/cap))
            mids=nodes+cap*.5
            vals=np.asarray([evaluate(t)[1] for t in mids])
            total=vals.sum(axis=0)*cap
            grid=np.r_[lo,mids,hi]
            statuses=[evaluate(t)[0] for t in grid]
            transitions=[]
            for a,b,sa,sb in zip(grid[:-1],grid[1:],statuses[:-1],statuses[1:]):
                if sa==sb: continue
                l,r=float(a),float(b)
                while r-l>1e-7:
                    mid=(l+r)/2
                    if evaluate(mid)[0]==sa:l=mid
                    else:r=mid
                transitions.append((l+r)/2)
            partition=[lo,*transitions,hi]
            totals={}
            for order in (4,8):
                points,weights=leggauss(order); integ=np.zeros(4); invalid=0
                for a,b in zip(partition[:-1],partition[1:]):
                    if not evaluate((a+b)/2)[0]:continue
                    # individual short panels within each detected eligible span to resolve variation
                    n=max(1, math.ceil((b-a)/.01))
                    w=(b-a)/n
                    for j in range(n):
                        m=a+(j+.5)*w
                        for p,wt in zip(points,weights):
                            s,val=evaluate(m+p*w/2)
                            if not s:invalid+=1
                            integ+=wt*w/2*val
                totals[str(order)]={"integral":integ.tolist(),"unexpected_noneligible_nodes":invalid}
            row={"width":cap,"midpoint":total.tolist(),"transitions":transitions,"gauss":totals}
            ray["meshes"].append(row)
            print(name,cap,"mid",total,"transitions",len(transitions),"gauss",totals, flush=True)
        out["rays"].append(ray)
        Path(report).write_text(json.dumps(out,indent=2,allow_nan=False), encoding="utf-8", newline="\n")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("original_hdf5"); p.add_argument("report_json")
    a=p.parse_args(); run(a.original_hdf5,a.report_json)
