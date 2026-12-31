"""Outward-rounded interval prototype for real dense radial polynomials.

Only finite binary64 inputs, round-to-nearest IEEE754 each operation. Unlike
the rational oracle, the interval method can refuse ambiguous root regions.
No certificate about the integration error or rounded native radius evaluator.
"""
from dataclasses import dataclass
from math import nextafter, inf, isfinite, comb
from radial_bernstein import Isolation, RootInterval

@dataclass(frozen=True)
class I:
    lo: float
    hi: float
    def __post_init__(self):
        if not (isfinite(self.lo) and isfinite(self.hi) and self.lo<=self.hi):
            raise ArithmeticError("nonfinite interval or invalid bounds")
    @staticmethod
    def point(x):
        x=float(x)
        return I(x,x)
    def __neg__(self):return I(-self.hi,-self.lo)
    def __add__(self,b):
        if self.lo==self.hi==0:return b
        if b.lo==b.hi==0:return self
        if self.lo==self.hi==-b.lo==-b.hi:return ZERO
        return I(nextafter(self.lo+b.lo,-inf),nextafter(self.hi+b.hi,inf))
    def __mul__(self,b):
        if self.lo==self.hi==0 or b.lo==b.hi==0:return ZERO
        if self.lo==self.hi==1:return b
        if b.lo==b.hi==1:return self
        vals=[x*y for x in (self.lo,self.hi) for y in (b.lo,b.hi)]
        if not all(map(isfinite,vals)):raise ArithmeticError("interval overflow")
        return I(nextafter(min(vals),-inf),nextafter(max(vals),inf))
    def __truediv__(self,b):
        if b.lo<=0<=b.hi:raise ArithmeticError("interval division by zero")
        return self*I(nextafter(1/b.hi,-inf),nextafter(1/b.lo,inf))
    def sign(self):
        if self.lo>0:return 1
        if self.hi<0:return -1
        if self.lo==self.hi==0:return 0
        return None
ZERO=I.point(0);ONE=I.point(1);HALF=I.point(.5)

def add(a,b):
    return [(a[i] if i<len(a) else ZERO)+(b[i] if i<len(b) else ZERO)
            for i in range(max(len(a),len(b)))]

def mul(a,b):
    out=[ZERO]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):out[i+j]=out[i+j]+x*y
    return out

def dense_component(y_old,F):
    if len(F)!=7:raise ValueError("seven dense coefficients required")
    p=[ZERO]
    for ct,f in enumerate(reversed(F)):
        p=mul(add(p,[I.point(f)]),[ZERO,ONE] if ct%2==0 else [ONE,-ONE])
    return add(p,[I.point(y_old)])

def radial_polynomial(x,y,z,a,r):
    a,r=I.point(a),I.point(r)
    if r.lo<=0:raise ValueError("radius must be positive")
    a2,r2=a*a,r*r
    sq=add(add(mul(x,x),mul(y,y)),mul(z,z))
    return add(add([r2*r2+r2*a2],[-r2*v for v in sq]),[-a2*v for v in mul(z,z)])

def bernstein(p):
    p=list(p)
    while len(p)>1 and p[-1].sign()==0:p.pop()
    n=len(p)-1
    return [sum_intervals(p[k]*(I.point(comb(i,k))/I.point(comb(n,k))) for k in range(i+1)) for i in range(n+1)]

def sum_intervals(xs):
    s=ZERO
    for x in xs:s=s+x
    return s

def split_half(b):
    a=list(b);left=[a[0]];right=[a[-1]]
    while len(a)>1:
        a=[x*HALF+y*HALF for x,y in zip(a[:-1],a[1:])]
        left.append(a[0]);right.append(a[-1])
    return left,right[::-1]

def variations(b):
    signs=[x.sign() for x in b]
    if None in signs:return None
    nz=[s for s in signs if s]
    return sum(x!=y for x,y in zip(nz[:-1],nz[1:]))

def evaluate(b,u):
    a=list(b);v=I.point(u);w=I.point(1-u)
    while len(a)>1:a=[x*w+y*v for x,y in zip(a[:-1],a[1:])]
    return a[0]


def shrink_single(co,lo,hi,bits,max_depth,d,budget):
    # A previously certified unique simple root with strict opposite endpoint
    # signs. Use dyadic quarter probes if a midpoint straddles zero.
    a,b=0.,1.;width=hi-lo;left=co[0].sign();used=0
    for _ in range(max_depth-d):
        if (b-a)*width<=2.**-bits:return lo+width*a,lo+width*b,True,used
        m=(a+b)*.5
        if (m*2.**(max_depth-d))%1!=0:break
        if used>=budget:break
        used+=1;s=evaluate(co,m).sign()
        if s==left:a=m
        elif s==-left:b=m
        elif s==0:return lo+width*m,lo+width*m,True,used
        else:
            if (b-a)*width<=2.**-(max_depth-1):break
            old_a,old_b=a,b
            for u in ((a+m)*.5,(m+b)*.5):
                if not a<u<b:continue
                if (u*2.**(max_depth-d))%1!=0:continue
                if used>=budget:break
                used+=1;s=evaluate(co,u).sign()
                if s==left:a=u
                elif s==-left:b=u
                elif s==0:return lo+width*u,lo+width*u,True,used
            if a==old_a and b==old_b:break
    return lo+width*a,lo+width*b,(b-a)*width<=2.**-bits,used


def isolate(p,*,bits=24,max_depth=48,max_nodes=10000):
    if not (isinstance(bits,int) and isinstance(max_depth,int) and 0<bits<=max_depth<=52
            and isinstance(max_nodes,int) and max_nodes>0):raise ValueError("invalid isolation budget")
    b=bernstein(p)
    if all(x.sign()==0 for x in b):return Isolation((),((0.,1.,"identically_zero"),),0)
    stack=[(0.,1.,b,0)];roots=set();unresolved=[];visited=0
    while stack:
        lo,hi,co,d=stack.pop()
        if visited>=max_nodes:
            unresolved.append((lo,hi,"budget"))
            unresolved.extend((a,b,"budget") for a,b,_,_ in stack);break
        visited+=1
        if co[0].sign()==0:roots.add(RootInterval(lo,lo,"exact"))
        if co[-1].sign()==0:roots.add(RootInterval(hi,hi,"exact"))
        v=variations(co)
        if v==0:continue
        # A strict sign change and monotone Bernstein differences also certify
        # a single root even when one internal coefficient straddles zero.
        left_sign,right_sign=co[0].sign(),co[-1].sign()
        mono=[(y+-x).sign() for x,y in zip(co[:-1],co[1:])]
        if left_sign in (-1,1) and right_sign==-left_sign and (
            all(s==1 for s in mono) or all(s==-1 for s in mono)):v=1
        if v==1 and left_sign in (-1,1) and right_sign==-left_sign:
            a,b,ok,used=shrink_single(co,lo,hi,bits,max_depth,d,max_nodes-visited)
            visited+=used
            if ok:roots.add(RootInterval(a,b,"exact" if a==b else "single"))
            else:unresolved.append((a,b,"uncertain_bracket"))
            continue
        if v==1 and hi-lo<=2.**-bits:
            roots.add(RootInterval(lo,hi,"single"));continue
        if d>=max_depth or (v is None and hi-lo<=2.**-bits):
            unresolved.append((lo,hi,"uncertain" if v is None else f"variation_{v}"));continue
        l,r=split_half(co);mid=(lo+hi)/2
        # If the known single root's midpoint cannot be certified, retain
        # the certified parent bracket as unresolved, not a false negative.
        if v==1 and l[-1].sign() is None:
            unresolved.append((lo,hi,"ambiguous_split"));continue
        stack.append((mid,hi,r,d+1));stack.append((lo,mid,l,d+1))
    return Isolation(tuple(sorted(roots,key=lambda x:(x.lo,x.hi))),tuple(sorted(unresolved)),visited)
