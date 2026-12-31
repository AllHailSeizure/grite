"""Exact rational emitter boundary plan for the independent Python reference."""
from dataclasses import dataclass
from fractions import Fraction as Q
from grite_reference.radial_bernstein import dense_component,radial_polynomial,isolate

@dataclass
class Plan:
    roots: list
    side: int
    power: list
    start: float
    end: float
    def inside(self,t):
        if self.side:return self.side>0
        u=Q(max(0.,min(1.,(t-self.start)/(self.end-self.start))))
        value=Q(0)
        for c in reversed(self.power):value=value*u+c
        return value>=0

def plan(segment,spin,radius,retained_end):
    # Exact conservative recurrence bounds over all u in [0,1]; no root
    # pruning based on endpoint or finite sample signs.
    box=[]
    for j in (1,2,3):
        lo=hi=Q(0)
        for f in reversed(segment.F[:,j]):
            lo=min(Q(0),lo+Q(float(f)))
            hi=max(Q(0),hi+Q(float(f)))
        y=Q(float(segment.y_old[j]));box.append((lo+y,hi+y))
    min2=[];max2=[]
    for lo,hi in box:
        min2.append(Q(0) if lo<=0<=hi else min(lo*lo,hi*hi))
        max2.append(max(lo*lo,hi*hi))
    r2=Q(float(radius))**2;a2=Q(float(spin))**2
    offset=r2*r2+r2*a2
    low=offset-r2*sum(max2)-a2*max2[2]
    high=offset-r2*sum(min2)-a2*min2[2]
    a,b=float(segment.t_old),float(segment.t)
    if low>0 or high<0:return Plan([],1 if low>0 else -1,[],a,b)
    coords=[dense_component(segment.y_old[j],segment.F[:,j]) for j in (1,2,3)]
    power=radial_polynomial(*coords,spin,radius)
    result=isolate(power,bits=52,max_depth=80)
    retained=(Q(retained_end)-Q(a))/(Q(b)-Q(a))
    if any(lo<=retained for lo,_,_ in result.unresolved):
        raise RuntimeError("emitting radius crossing cannot be resolved")
    roots=[]
    for interval in result.roots:
        if interval.lo>retained:continue
        t=a+(b-a)*float((interval.lo+interval.hi)/2)
        if roots and t<=roots[-1]:raise RuntimeError("emitting radius roots not distinguishable in affine coordinates")
        roots.append(t)
    return Plan(roots,0,power,a,b)
