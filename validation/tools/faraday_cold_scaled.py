"""Independent scaled susceptibility probe for high harmonic cold plasma.

The equations are the same Shcherbakov (2008) contour integrands as
faraday_contour.py, but the Maxwell-Juettner Bessel normalization is divided
inside the integrand to avoid vanishing K_2(1/Theta) at low Theta. This tool
does not change any runtime GRITE coefficients or admitted domain.
"""
import cmath
import math
import warnings
import numpy as np
from scipy.integrate import quad, IntegrationWarning
from scipy.special import kve

E=4.80320680e-10
ME=9.1093826e-28
C=2.99792458e10


def pair_scaled(theta, ratio, co, angle=.1, cutoff=2000., rtol=1e-10):
    if (not all(math.isfinite(v) for v in (theta,ratio,co,angle,cutoff,rtol)) or
            not (.001<=theta<=100 and 100<=ratio<=1e13 and
                 0<abs(co)<1 and 0<angle<.3 and cutoff>0 and 0<rtol<1)):
        raise ValueError("outside diagnostic domain")
    b=1/ratio; s2=1-co*co; p=1/theta
    u=cmath.exp(1j*angle)
    norm=kve(2,p)
    def integrands(t):
        a=u*t; z=b*a
        omc=2*cmath.sin(z/2)**2
        if abs(z)<.5:
            z2=z*z
            smz=z*z2*(-1/6+z2*(1/120+z2*(-1/5040+z2*(1/362880+z2*(-1/39916800+z2/6227020800)))))
            omc2=z2*z2*(-1/12+z2*(1/360+z2*(-1/20160+z2*(1/1814400+z2*(-1/239500800+z2/43589145600)))))
        else:
            smz=cmath.sin(z)-z
            omc2=2*omc-z*z
        r2diff=-2j*p*a+s2/b**2*omc2
        R2=p*p+r2diff
        R=cmath.sqrt(R2)
        if R.real<=0:
            raise RuntimeError("branch crossed")
        # R-p = (R^2-p^2)/(R+p), retaining the small complex difference.
        exponential=cmath.exp(-r2diff/(R+p))
        k2=kve(2,R)*exponential/(norm*R2)
        k3=kve(3,R)*exponential/(norm*R*R2)
        diff=s2*omc*k2-s2/b**2*(co*co*smz*smz+omc*omc)*k3
        a12=-co*cmath.sin(z)*k2+s2/b**2*co*smz*omc*k3
        # Normalize by p^2 before adaptive integration, not after the
        # error estimate, for comparably scaled cold/warm dimensionless terms.
        return ((u*diff).imag*ratio**2*p*p,(u*a12).real*ratio*p*p)
    points=[x for x in [.01,.1,1,10,100,500,1000,2000,5000,10000,20000,50000,100000] if x<cutoff]
    with warnings.catch_warnings():
        warnings.simplefilter("error", IntegrationWarning)
        iq,eq=quad(lambda t:integrands(t)[0],0,cutoff,epsabs=rtol*1e-4,epsrel=rtol,points=points,limit=2000)
        iv,ev=quad(lambda t:integrands(t)[1],0,cutoff,epsabs=rtol*1e-4,epsrel=rtol,points=points,limit=2000)
    nc=E*30/(2*np.pi*ME*C)
    pref=E*E/(ME*C*nc*ratio)
    ans=(pref*iq/ratio**2,2*pref*iv/ratio,pref*eq/ratio**2,2*pref*ev/ratio)
    if not all(math.isfinite(v) for v in ans) or ans[0]==0 or ans[1]==0:
        raise RuntimeError("unresolved scaled reference")
    return ans


def asymptotic_scaled(theta, ratio, cosine):
    """Shcherbakov eqs 34–35 with scaled modified Bessel ratios."""
    k0,k1,k2=[kve(i,1/theta) for i in range(3)]
    nu=E*30/(2*np.pi*ME*C)*ratio
    sc=E*E/(ME*C*nu)
    return (-sc/ratio**2*(1-cosine*cosine)*(k1/k2+6*theta),
            2*sc/ratio*cosine*k0/k2)
