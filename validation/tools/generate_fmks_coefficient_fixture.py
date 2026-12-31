"""Independent mathematical Leung/K2 and Planck upper-bound controls."""
import math
import random
from pathlib import Path

import mpmath as mp

mp.mp.dps=80


def up(value):
    number=float(value)
    return math.nextafter(number,math.inf) if mp.mpf(number)<value else number


def rows():
    rng=random.Random(93101)
    e,me,c,h=map(mp.mpf,[4.80320425e-10,9.1093837015e-28,2.99792458e10,6.62607015e-27])
    pi=mp.mpf(math.pi)
    pref=mp.sqrt(2)*pi*e**2/(3*c)
    for _ in range(240):
        params=tuple(float(mp.power(10,mp.mpf(rng.uniform(a,b)))) for a,b in
                     [(-.8,2.5),(-4,3),(-4,12),(1,8),(-5,0),(-2,2)])+(9.6e14,)
        theta,B,ne,ratio,pitch,om,rg=map(mp.mpf,params)
        nc=e*B/(2*pi*me*c); nu=nc*ratio
        nus=mp.mpf(2)/9*nc*theta**2*pitch
        y=(nu/nus)**(mp.mpf(1)/3)
        j=ne*pref*nus/mp.besselk(2,1/theta)*y*(y+2**(mp.mpf(11)/12))**2*mp.exp(-y)
        x=h*nu/(theta*me*c*c)
        planck=2*h*nu**3/(c*c*mp.expm1(x))
        yield (*params,up(j*rg/om**2),up(j/planck*rg*om))


if __name__=="__main__":
    target=Path(__file__).resolve().parents[1]/"python/fixtures/fmks-coefficient-bounds.txt"
    target.write_text("\n".join(" ".join(str(v) for v in row) for row in rows())+"\n",encoding="ascii")
