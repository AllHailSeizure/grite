import math,time,json
import numpy as np
from scipy.special import jv,jvp,kv
from scipy.special import roots_legendre

# IEEE/IAU sign follows the authors' explicitly corrected implementation:
# https://github.com/AFD-Illinois/symphony/blob/a869c6bc2ee31ce5e211f8d201523c6c8f0c87c9/src/integrator/integrands.c
# The minus sign printed in Marszewski et al. Eq. A2 conflicts with Eq. 30.
def harmonic(theta,R,c,order=128,gmax_mul=35):
    s=np.sqrt(1-c*c)
    nodes,weights=roots_legendre(order)
    result=np.zeros(3)
    nmin=math.ceil(R*s)
    nmax=math.ceil(R*(gmax_mul*theta+1)*(1+abs(c)))
    for n0 in range(nmin,nmax+1,64):
        n=np.arange(n0,min(n0+64,nmax+1))[:,None]
        r=n/R
        delta=abs(c)*np.sqrt(np.maximum(0,r*r-s*s))
        lo=np.maximum(1.,(r-delta)/(s*s))
        hi=np.minimum((r+delta)/(s*s),gmax_mul*theta+1)
        valid=hi[:,0]>lo[:,0]
        n=n[valid];lo=lo[valid];hi=hi[valid]
        if not n.size:continue
        mid=(lo+hi)/2; half=(hi-lo)/2
        g=mid+half*nodes
        beta=np.sqrt(1-1/g**2)
        bc=(1-n/(R*g))/c
        N=np.sqrt(np.maximum(0,beta**2-bc**2))
        M=(c-bc)/s
        z=R*g*s*N
        J=jv(n,z)
        Jd=jvp(n,z)
        f=(g*g*np.exp(-g/theta))*weights*half
        x=M*J;y=N*Jd
        result+=np.array([np.sum(f*(x*x+y*y)),np.sum(f*(x*x-y*y)),np.sum(f*(2*x*y))])
    return result*np.pi*R/(theta*kv(2,1/theta)*abs(c))

def fit(theta,R,c):
    s=np.sqrt(1-c*c);X=R/((2/9)*s*theta**2)
    P=math.sqrt(2)*math.pi/27*s
    h=2**(11/12)*X**(1/6)
    q=(7*theta**(.96)+35)/(10*theta**(.96)+75)
    e=math.exp(-X**(1/3))
    return e*np.array([P*(math.sqrt(X)+h)**2,-P*(math.sqrt(X)+q*h)**2,c/theta*(math.pi/3*(1+X**(1/3))+(2/300)*math.sqrt(X)+(2*math.pi/19)*X**(2/3))])
if __name__=='__main__':
    records=[]
    for theta,R,c in [(3,100,.5),(5,100,.5),(10,100,.5),(5,100,.8),(10,200,.5)]:
        t=time.monotonic()
        a=harmonic(theta,R,c,96)
        b=harmonic(theta,R,c,192)
        f=fit(theta,R,c)
        record={"theta":theta,"ratio":R,"cosine":c,"J":b.tolist(),"J_coarse":a.tolist(),
                "relative_quadrature_change":abs(a/b-1).tolist(),
                "raw_fit_relative_error":(f/b-1).tolist(),"elapsed_seconds":time.monotonic()-t}
        records.append(record)
        print(json.dumps(record),flush=True)
