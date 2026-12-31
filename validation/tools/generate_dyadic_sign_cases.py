"""Frozen binary64 input and exact rational sign for native dyadic verification."""
from pathlib import Path
from fractions import Fraction as Q
import argparse,json,math,random
from radial_bernstein import dense_component,radial_polynomial,isolate

def generate(fixture):
    cases=[];roots=[]
    report=json.loads(Path(fixture).read_text())
    for row in report["rays"]:
        for item in row["unresolved"]:
            if "dense_F" not in item:continue
            y,f=item["dense_y_old"],item["dense_F"]
            a,r=report["spin"],item["radius"]
            roots.append((y,f,a,r))
            for u in (0.,2.**-44,2.**-43,2.**-42,2.**-41,2.**-30,1.):
                cases.append((y,f,a,r,u))
    rng=random.Random(727)
    for i in range(128):
        def value():
            return math.ldexp(rng.uniform(-1.,1.),rng.randint(-500,500)) if i%2 else rng.uniform(-2,2)
        y=[value() for _ in range(3)];f=[[value() for _ in range(3)] for _ in range(7)]
        a= value(); r=abs(value()) or 1.
        u=rng.choice([0.,1.,2.**-52,math.nextafter(1.,0.),rng.random()])
        cases.append((y,f,a,r,u))
    cases.append(([3.,4.,0.],[[0.,0.,0.]]*7,0.,5.,0.))
    def power_and_prefix(y,f,a,r):
        fs=[[row[j] for row in f] for j in range(3)]
        p=radial_polynomial(*[dense_component(y[j],fs[j]) for j in range(3)],a,r)
        return p,[*y,*fs[0],*fs[1],*fs[2],a,r]
    lines=[str(len(cases))]
    for y,f,a,r,u in cases:
        p,pre=power_and_prefix(y,f,a,r)
        v=sum(c*Q(u)**k for k,c in enumerate(p));sign=(v>0)-(v<0)
        lines.append(" ".join(str(x) for x in [*pre,u,sign]))
    lines.append(str(len(roots)))
    for y,f,a,r in roots:
        p,pre=power_and_prefix(y,f,a,r)
        ref=isolate(p,bits=62,max_depth=80)
        if ref.unresolved or len(ref.roots)!=1:raise RuntimeError("camera oracle not resolved")
        root=ref.roots[0]
        lines.append(" ".join(str(x) for x in [*pre,float(root.lo),float(root.hi)]))
    return "\n".join(lines)+"\n"
if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("fixture",type=Path);ap.add_argument("output",type=Path)
    args=ap.parse_args();args.output.write_text(generate(args.fixture),encoding="utf-8")
