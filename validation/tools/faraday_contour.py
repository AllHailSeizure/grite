"""Development-only independent Faraday susceptibility diagnostic.

Direct contour quadrature of Shcherbakov (2008), equations 5-10, 11, 34-35:
https://arxiv.org/abs/0809.0012. No GRITE runtime code or fit values feed
the integral. Eta=-1 for electrons; in the projected magnetic-field e1
basis rho_Q=-Re(alpha11-alpha22)/nu, rho_V=2 Im(alpha12)/nu.
B=30 G, ne=1 cm^-3, CGS constants as printed below (minor differences
from current GRITE constants are retained in the frozen reference).
The separate fit() is for reporting errors, not an integral input.
The contour and cutoff checks are sampled numerical convergence controls,
not a rigorous remainder bound or a continuous validated coefficient domain.
Run with NumPy/SciPy; JSONL output intentionally includes unsupported states
and the known conversion-sign failure.
"""
import numpy as np
from scipy.special import kv
from scipy.integrate import quad
import math, cmath, json, sys
# Shcherbakov 2008 equations 5-10, 11, 34, 35, with eta=-1.
# Integrate separate difference and off-diagonal rather than two large diagonals.
def pair(T, ratio,c,ang=.1,Tmax=1000,rtol=1e-10):
    b=1/ratio;s2=1-c*c;p=1/T
    u=cmath.exp(1j*ang)
    def integrands(t):
        a=u*t
        z=b*a
        omc=2*cmath.sin(z/2)**2
        if abs(z)<.5:
            z2=z*z
            # sin z - z and 2(1-cos z)-z^2 by their Taylor sums.
            smz=z*z2*(-1/6+z2*(1/120+z2*(-1/5040+z2*(1/362880+z2*(-1/39916800+z2/6227020800)))))
            omc2=z2*z2*(-1/12+z2*(1/360+z2*(-1/20160+z2*(1/1814400+z2*(-1/239500800+z2/43589145600)))))
        else:
            smz=cmath.sin(z)-z
            omc2=2*omc-z*z
        # principal branch Re R > 0; an observed sign/cut crossing is a failure
        R2=p*p-2j*p*a+s2/(b*b)*omc2
        R=cmath.sqrt(R2)
        if R.real <=0:
            raise RuntimeError('branch crossed')
        k2=kv(2,R)/R2
        k3=kv(3,R)/(R*R2)
        diff=s2*omc*k2-s2/(b*b)*(c*c*smz*smz+omc*omc)*k3
        a12=-c*cmath.sin(z)*k2+s2/(b*b)*c*smz*omc*k3
        return (u*diff).imag*ratio**2,(u*a12).real*ratio
    E=4.80320680e-10;M=9.1093826e-28;C=2.99792458e10;B=30.;ne=1.
    nc=E*B/(2*np.pi*M*C);nu=nc*ratio
    pref=ne*E*E/(M*C*nu)*p*p/kv(2,p)
    iq,eq=quad(lambda t:integrands(t)[0],0,Tmax,epsabs=rtol*1e-4,epsrel=rtol,points=[x for x in [0.01,.1,1,10,100,500,1000,2000,5000,10000,20000,50000,100000] if x<Tmax],limit=500)
    iv,ev=quad(lambda t:integrands(t)[1],0,Tmax,epsabs=rtol*1e-4,epsrel=rtol,points=[x for x in [0.01,.1,1,10,100,500,1000,2000,5000,10000,20000,50000,100000] if x<Tmax],limit=500)
    return pref*iq/ratio**2,2*pref*iv/ratio, pref*eq/ratio**2,2*pref*ev/ratio
def fit(T,ratio,c):
    B=30.;ne=1.;e=4.80320680e-10;m=9.1093826e-28;cl=2.99792458e10
    nu=e*B/(2*math.pi*m*cl)*ratio
    s=math.sqrt(1-c*c);X=4.5*ratio/(s*T*T);root=math.sqrt(X);inv=1/root
    extra=(.011*math.exp(-1.69*inv)-.003135*X**(4/3))*.5*(1+math.tanh(10*math.log(.6648*inv)))
    f=2.011*math.exp(-19.78*X**(-.5175))-math.cos(39.89*inv)*math.exp(-70.16*X**(-.6))-.011*math.exp(-1.69*inv)+extra
    dJ=.4379*math.log1p(1.3414*X**(-.7515));scale=ne*e*e/(m*cl*nu);k0,k1,k2=[kv(i,1/T) for i in range(3)]
    return -scale/ratio**2*s*s*f*(k1/k2+6*T),2*scale/ratio*c*(k0-dJ)/k2

def asymptotic(T,ratio,c):
    e=4.80320680e-10;m=9.1093826e-28;cl=2.99792458e10
    nu=e*30/(2*math.pi*m*cl)*ratio;sc=e*e/(m*cl*nu)
    k0,k1,k2=[kv(i,1/T) for i in range(3)]
    return -sc/ratio**2*(1-c*c)*(k1/k2+6*T),2*sc/ratio*c*k0/k2

def cases():
    cases = [(10,100,.5),(10,200,.5),(10,205,.5),(10,210,.5),(10,215,.5),
             (10,500,.8),(10,100,-.5),(10,1000,.5),(3,100,.5)]
    # Three provisional X>=20 boundary controls across temperature.
    for T,c,X in [(3,.5,20.5),(10,-.5,20.5),(30,.8,20.5),
                  (3,-.8,25.),(10,.5,25.),(30,-.5,25.)]:
        ratio=max(100.,X*math.sqrt(1-c*c)*T*T/4.5)
        cases.append((T,ratio,c))
    cases += [(10,1e6,.5),(10,1e8,.5),(.1,1e4,.5)]
    return list(dict.fromkeys(cases))

if __name__=='__main__':
    for T,ratio,c in cases():
        runs=[]
        tmax=100000 if ratio>=1e6 else (10000 if T>=30 or ratio>=1e4 else 2000)
        for a,t in [(.05,tmax),(.1,tmax),(.2,tmax),(.1,tmax/2),(.1,tmax*2)]:
            q,v,eq,ev=pair(T,ratio,c,a,t)
            runs.append([a,t,q,v,eq,ev])
        q,v=runs[-1][2:4];fq,fv=fit(T,ratio,c)
        rel=[abs(fq/q-1),abs(fv/v-1)]
        conv=max(max(abs(r[2]/q-1),abs(r[3]/v-1)) for r in runs)
        aq,av=asymptotic(T,ratio,c)
        print(json.dumps(dict(theta=T,ratio=ratio,cosine=c,X=4.5*ratio/(math.sqrt(1-c*c)*T*T),
                fit=[fq,fv],reference=[q,v],relative_error=rel,max_relative_run_change=conv,
                asymptotic=[aq,av],relative_asymptotic_difference=[abs(q/aq-1),abs(v/av-1)],runs=runs)),flush=True)
