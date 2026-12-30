import json,subprocess,sys,concurrent.futures
from itertools import product
from pathlib import Path
states=[(3,100,.1),(5,100,-.5),(10,500,.8),(20,3000,-.5),(50,30000,.5),(100,1000000,.95)]
def probe(args):
    T,r,c,pol,kind=args
    try:
        p=subprocess.run([sys.executable,str(Path(__file__).with_name("emissivity_probe.py")),str(T),str(r),str(c),str(pol),kind],capture_output=True,text=True,timeout=60)
        if p.returncode==0:
            return json.loads(p.stdout)
        return dict(theta=T,ratio=r,cosine=c,pol=pol,kind=kind,exit=p.returncode,stderr=p.stderr[-500:])
    except subprocess.TimeoutExpired:return dict(theta=T,ratio=r,cosine=c,pol=pol,kind=kind,timeout_s=60)
if __name__=="__main__":
    with concurrent.futures.ProcessPoolExecutor(max_workers=2) as pool:
        for row in pool.map(probe,[(T,r,c,p,k) for T,r,c in states for k,p in product(["j","alpha"],[15,16,18])]):
            print(json.dumps(row),flush=True)
