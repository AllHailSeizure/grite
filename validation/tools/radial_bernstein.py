"""Exact-rational radial event isolation for the mathematical DOP853 dense polynomial.

Diagnostic, not production geodesic certification. Coefficients are exact
rational representations of the finite binary64 interpolation inputs. The
enclosed root is of the real polynomial, not a guarantee of physical ray
accuracy or of a rounded native evaluator.
"""
from dataclasses import dataclass
from fractions import Fraction as Q
from math import comb


def add(a,b):
    return [ (a[i] if i<len(a) else Q(0))+(b[i] if i<len(b) else Q(0))
             for i in range(max(len(a),len(b))) ]


def mul(a,b):
    out=[Q(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):out[i+j]+=x*y
    return out


def dense_component(y_old,F):
    """GRITE DOP853 dense recurrence on normalized affine u in [0,1]."""
    if len(F)!=7:raise ValueError("seven dense coefficients required")
    p=[Q(0)]
    for ct,f in enumerate(reversed(F)):
        p=mul(add(p,[Q(f)]),[Q(0),Q(1)] if ct%2==0 else [Q(1),Q(-1)])
    return add(p,[Q(y_old)])


def radial_polynomial(x,y,z,a,r):
    """Fixed Kerr radius r>0: r^4 - r²(|x|²-a²) - a² z²."""
    a,r=Q(a),Q(r)
    if r<=0:raise ValueError("radial event must be positive")
    sq=add(add(mul(x,x),mul(y,y)),mul(z,z))
    return add(add([r**4+r*r*a*a],[-r*r*v for v in sq]),
               [-a*a*v for v in mul(z,z)])


def bernstein(power):
    """Convert exact power-basis polynomial on [0,1] to Bernstein coefficients."""
    p=list(map(Q,power))
    while len(p)>1 and p[-1]==0:p.pop()
    n=len(p)-1
    return [sum((p[k]*Q(comb(i,k),comb(n,k)) for k in range(i+1)),Q(0))
            for i in range(n+1)]


def split_half(b):
    """Exact de Casteljau subdivision."""
    a=list(b);left=[a[0]];right=[a[-1]]
    while len(a)>1:
        a=[(x+y)/2 for x,y in zip(a[:-1],a[1:])]
        left.append(a[0]);right.append(a[-1])
    return left,right[::-1]


def variations(b):
    signs=[1 if k>0 else -1 for k in b if k]
    return sum(a!=c for a,c in zip(signs[:-1],signs[1:]))


@dataclass(frozen=True)
class RootInterval:
    lo: Q
    hi: Q
    kind: str  # exact endpoint/root or single simple real root bracket


@dataclass(frozen=True)
class Isolation:
    roots: tuple
    unresolved: tuple
    visited: int


def isolate(power, *, bits=42, max_depth=60, max_nodes=10000):
    """Isolate all finite-polynomial roots or return explicit unresolved regions.

    Sign variation is an exact upper bound with parity on (0,1). Zero variation
    certifies no interior roots. One certifies exactly one (simple) root. Higher
    variation is subdivided even for same-sign endpoints. Repeated irrational
    roots can remain unresolved, and are never classified as empty. A repeated
    rational dyadic root at a split endpoint is retained once. A polynomial
    identically zero is unresolved everywhere.
    """
    if not isinstance(bits,int) or not isinstance(max_depth,int) or not 0<bits<=max_depth<=120:
        raise ValueError("invalid isolation precision")
    if not isinstance(max_nodes,int) or max_nodes<=0:raise ValueError("invalid isolation budget")
    b=bernstein(power)
    if not any(b):return Isolation((),((Q(0),Q(1),"identically_zero"),),0)
    stack=[(Q(0),Q(1),b,0)];roots=set();unresolved=[];visited=0
    eps=Q(1,2**bits)
    while stack:
        lo,hi,co,d=stack.pop();visited+=1
        if visited>max_nodes:
            unresolved.append((lo,hi,"budget"))
            unresolved.extend((a,b,"budget") for a,b,_,_ in stack);break
        if co[0]==0:roots.add(RootInterval(lo,lo,"exact"))
        if co[-1]==0:roots.add(RootInterval(hi,hi,"exact"))
        v=variations(co)
        if v==0:continue
        if v==1 and hi-lo<=eps:
            roots.add(RootInterval(lo,hi,"single"));continue
        if d>=max_depth:
            unresolved.append((lo,hi,f"variation_{v}"));continue
        left,right=split_half(co);mid=(lo+hi)/2
        stack.append((mid,hi,right,d+1));stack.append((lo,mid,left,d+1))
    return Isolation(tuple(sorted(roots,key=lambda r:(r.lo,r.hi))),tuple(sorted(unresolved)),visited)
