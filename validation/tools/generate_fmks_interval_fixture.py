"""Freeze bounded interval controls from independent mpmath (100 digits).

The generated endpoints enclose high-precision reference extrema with
binary64 endpoints, not native interval results.
"""
import math
import random
from pathlib import Path

import mpmath as mp

mp.mp.dps = 100


def enclosing_floats(lo, hi):
    low, high = float(lo), float(hi)
    if mp.mpf(low) > lo:
        low = math.nextafter(low, -math.inf)
    if mp.mpf(high) < hi:
        high = math.nextafter(high, math.inf)
    return low, high


def rows():
    rng = random.Random(561)
    functions = {"l": mp.log, "e": mp.exp, "s": mp.sin, "c": mp.cos,
                 "a": mp.atan, "q": mp.sqrt}
    cases = []
    for op in functions:
        for index in range(200):
            if op == "l":
                a,b = sorted(math.ldexp(rng.uniform(.5,1),rng.randint(-900,900)) for _ in range(2))
            elif op == "e":
                a,b = sorted(rng.uniform(-1,1) for _ in range(2))
            elif op in ("s","c"):
                a,b = sorted(rng.uniform(-32,32) for _ in range(2))
            elif op == "a":
                a,b = sorted(math.ldexp(rng.uniform(-1,1),rng.randint(-900,900)) for _ in range(2))
            else:
                a,b = sorted(math.ldexp(rng.uniform(.5,1),rng.randint(-400,400)) for _ in range(2))
            cases.append((op, a, a if index%3==0 else b))
    for op,x in [("s",math.pi/2),("c",math.pi),("s",0.),("c",0.),("a",1.),("a",.4),
                 ("l",1.),("l",math.nextafter(1.,math.inf)),("q",0.),("e",0.)]:
        cases.append((op,x,x))
    for op,a,b in cases:
        fn = functions[op]
        ref = [fn(mp.mpf(a)),fn(mp.mpf(b))]
        if op in ("s","c"):
            ref += [fn(mp.pi*k/2) for k in range(-22,23) if mp.mpf(a)<=mp.pi*k/2<=mp.mpf(b)]
        yield (op,a,b,*enclosing_floats(min(ref),max(ref)))
    # Radial grid center roots on the synthetic Schwarzschild linear ray.
    # Use the same represented grid parameters, but independent exp and inverse.
    for k in (1,2,3):
        threshold = mp.mpf(.5*.4)+k*mp.mpf(.4)
        u = (mp.exp(threshold)-mp.mpf(1.8))/mp.mpf(2.8)
        yield ("r",k,0,*enclosing_floats(u,u))
    # Equatorial Cartesian straight path x=3, y=-2+4u, z=0.
    # Independent azimuth event at represented centers +/- pi0/8.
    for k in (-1,0):
        phi=mp.mpf(math.pi/8)+k*mp.mpf(math.pi/4)
        u=(3*mp.tan(phi)+2)/4
        yield ("p",k%8,0,*enclosing_floats(u,u))
    # Meridional path x=3, y=0, z=-2+4u. Solve the represented FMKS
    # colatitude equation at the two internal center thresholds.
    pi0=mp.mpf(math.pi)
    hs=mp.mpf(.3)
    xt=mp.mpf(.82)
    norm=pi0/2/(1+1/(15*xt**14))
    for k,guess in ((1,.8),(2,.2)):
        x2=mp.mpf(.125)+k*mp.mpf(.25)
        y=2*x2-1
        G=pi0*x2+(1-hs)/2*mp.sin(2*pi0*x2)
        J=norm*y*(1+(y/xt)**14/15)+pi0/2
        def event(u):
            z=-2+4*u
            r=mp.sqrt(9+z*z)
            return mp.atan2(3,z)-(G+(J-G)/mp.sqrt(r))
        u=mp.findroot(event,guess)
        assert 0<u<1 and abs(event(u))<mp.mpf("1e-90")
        yield ("t",k,0,*enclosing_floats(u,u))


if __name__=="__main__":
    target = Path(__file__).resolve().parents[1]/"python/fixtures/interval-elementary-cases.txt"
    target.write_text("\n".join(" ".join(str(v) for v in row) for row in rows())+"\n", encoding="ascii")
