"""Predeclared sampling grid, not a continuous-domain validation claim."""
import json, math, warnings, concurrent.futures, sys
from faraday_contour import pair,fit
from scipy.integrate import IntegrationWarning
from itertools import product
def cases():
    for T,r,c in product([3.,5.,10.,20.,50.,100.],[100.,300.,1000.,3000.,10000.,30000.,100000.,300000.,1000000.],[.1,.5,.8,.95]):
        X=4.5*r/(math.sqrt(1-c*c)*T*T)
        if X>=20:yield T,r,c,X
def run(case):
    T,r,c,X=case
    result=dict(theta=T,ratio=r,cosine=c,X=X)
    try:
        t=100000 if T>=50 or r>=1e6 else (20000 if T>=20 or r>=10000 else 2000)
        controls=[(.1,t),(.05,t*2),(.2,t)]
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always",IntegrationWarning)
            runs=[[a,tt,*pair(T,r,c,a,tt)] for a,tt in controls]
        q,v=runs[1][2:4]
        conv=max(max(abs(row[2]/q-1),abs(row[3]/v-1)) for row in runs)
        fq,fv=fit(T,r,c)
        result.update(reference=[q,v],fit=[fq,fv],relative_errors=[abs(fq/q-1),abs(fv/v-1)],max_relative_run_change=conv,runs=runs,warnings=[str(x.message) for x in w])
    except Exception as exc:result["failure"]=repr(exc)
    return result
if __name__=="__main__":
    with concurrent.futures.ProcessPoolExecutor(max_workers=2) as pool:
        for row in pool.map(run,cases()):print(json.dumps(row),flush=True)
