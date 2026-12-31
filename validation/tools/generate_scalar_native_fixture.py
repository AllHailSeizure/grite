"""Generate independent exact/QUADPACK reference and Python-map controls.

Output columns: case source tau python_source python_tau (roundtrip binary64).
Use the existing scalar map implementation, not the native implementation.
"""
import math
from pathlib import Path

from scipy.integrate import quad

from scalar_transfer_quadrature import integrate_maps


def fixtures():
    def variable_j(t):
        return .2 + math.sin(t)**2
    def variable_k(t):
        return .1 + .25*t*t
    root = .3141592653
    kink = lambda t: 1 + 500*abs(t-root)
    slabs = [(.2,.3,2.,.4),(.8,.800001,3e4,5e4)]
    # A single narrow double crossing, disjoint from the first test.
    # Edges follow opposite sides of this narrow active region.
    narrow = [(.53491001,.53491002,1e6,2e7)]
    def slab_sample(intervals):
        return lambda t: next(((j,k) for a,b,j,k in intervals if a<t<b), (0.,0.))
    def exact_slabs(intervals):
        source=tau=0.
        for a,b,j,k in intervals:
            depth=k*(b-a)
            source+=math.exp(-tau)*j/k*-math.expm1(-depth)
            tau+=depth
        return source,tau
    yield "slab", lambda t:(2.,.3), [0.,4.], (2/.3*-math.expm1(-1.2),1.2)
    yield "variable",lambda t:(variable_j(t),variable_k(t)),[0.,3.],(
        quad(lambda t:variable_j(t)*math.exp(-(.1*t+.25*t**3/3)),0,3,epsabs=1e-13,epsrel=1e-13)[0],2.55)
    yield "disjoint",slab_sample(slabs),[0.,.2,.3,.8,.800001,1.],exact_slabs(slabs)
    yield "kink",lambda t:(kink(t),.2),[0.,root,1.],(
        quad(lambda t:kink(t)*math.exp(-.2*t),0,1,points=[root],epsabs=1e-12)[0],.2)
    yield "crossing",slab_sample(narrow),[0.,narrow[0][0],narrow[0][1],1.],exact_slabs(narrow)
    yield "vacuum",lambda t:(0.,0.),[0.,1.],(0.,0.)


def generate():
    rows=[]
    for name,sample,edges,ref in fixtures():
        result=integrate_maps(sample,edges,max_panel=1.,rtol=1e-8,atol_source=1e-12,atol_tau=1e-12)
        rows.append(f"{name} {ref[0]:.17g} {ref[1]:.17g} {result.source:.17g} {result.tau:.17g}")
    return "\n".join(rows)+"\n"


if __name__=="__main__":
    target=Path(__file__).resolve().parents[1]/"python/fixtures/scalar-native-cases.txt"
    target.write_text(generate(),encoding="ascii")
