"""Independent predeclared signed-pitch hold-out sampling."""
import json,math,concurrent.futures,numpy as np
from faraday_grid import run
def cases():
    rng=np.random.default_rng(20261230)
    for _ in range(64):
        T=np.exp(rng.uniform(np.log(3),np.log(100)))
        c=rng.uniform(-.95,.95);s=math.sqrt(1-c*c)
        r=np.exp(rng.uniform(np.log(max(100.,20*T*T*s/4.5)),np.log(1e6)))
        yield T,r,c,4.5*r/(s*T*T)
    count=0
    while count<64:
        T=np.exp(rng.uniform(np.log(3),np.log(100)))
        c=rng.uniform(-.95,.95);s=math.sqrt(1-c*c)
        X=rng.uniform(20.,25.)
        r=X*T*T*s/4.5
        if 100<=r<=1e6:
            count+=1
            yield T,r,c,X
if __name__=="__main__":
    with concurrent.futures.ProcessPoolExecutor(max_workers=2) as pool:
        for row in pool.map(run,cases()):print(json.dumps(row),flush=True)
