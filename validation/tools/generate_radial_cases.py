"""Generate native fixture from the independent exact-rational oracle."""
from pathlib import Path
from random import Random
import json
import argparse
from radial_bernstein import dense_component, radial_polynomial, isolate

def generate(dense_fixture):
    cases=[]
    for row in json.loads(Path(dense_fixture).read_text())['records']:
        cases.append((row['dense_y_old'],row['dense_F'],row['spin'],row['threshold']))
    rng=Random(411)
    for _ in range(64):
        y=[rng.uniform(-2,2) for _ in range(3)]
        f=[[rng.uniform(-2.5,2.5) for _ in range(3)] for _ in range(7)]
        cases.append((y,f,rng.uniform(0,.99),rng.uniform(.2,3.2)))
    lines=[str(len(cases))]
    for i,(y,f,a,r) in enumerate(cases):
        fs=[[row[j] for row in f] for j in range(3)]
        coords=[dense_component(y[j],fs[j]) for j in range(3)]
        exact=isolate(radial_polynomial(*coords,a,r))
        if exact.unresolved:raise RuntimeError("oracle unresolved")
        line=[*y,*fs[0],*fs[1],*fs[2],a,r,len(exact.roots),1]
        for root in exact.roots:line.extend((float(root.lo),float(root.hi),int(root.kind=="exact")))
        lines.append(" ".join(str(x) for x in line))
    return "\n".join(lines)+"\n"

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dense_fixture",type=Path);parser.add_argument("output",type=Path)
    args=parser.parse_args();args.output.write_text(generate(args.dense_fixture),encoding="utf-8")
