"""Check the published thermal fits against independently evaluated formulas.

The analytic fit comparison does not establish a new physical error bound.
Harmonic emissivity data are independent; Faraday fits remain provisional.
"""
import numpy as np
import pytest
from scipy.special import kv
native=pytest.importorskip("grite_reference.ks._native")

E=4.80320425e-10
ME=9.1093837015e-28
C=2.99792458e10
H=6.62607015e-27

@pytest.mark.parametrize("theta,ratio,cosine",[(3,100,.5),(5,100,.8),(10,500,-.5),(20,3e3,.1),(40,1e5,-.8),(100,1e6,.3)])
def test_publication(theta,ratio,cosine):
    B=10; ne=1e4
    nc=E*B/(2*np.pi*ME*C);nu=nc*ratio
    sine=np.sqrt(1-cosine**2)
    X=ratio/(2/9*sine*theta**2)
    # Independent evaluation of publication equations (30) and (33)-(37).
    common=np.sqrt(2)*np.pi/27*sine
    p=(7*theta**.96+35)/(10*theta**.96+75)
    I=common*(X**.5+2**(11/12)*X**(1/6))**2
    Q=-common*(X**.5+p*2**(11/12)*X**(1/6))**2
    V=cosine/theta*(np.pi/3+np.pi/3*X**(1/3)+2/300*X**.5+2*np.pi/19*X**(2/3))
    j,alpha,rho=native.polarized_thermal_fit(nu,ne,theta,B,cosine)
    j=np.array(j);alpha=np.array(alpha);rho=np.array(rho)
    np.testing.assert_allclose(j/j[0],[1,Q/I,0,V/I],rtol=1e-12,atol=1e-14)
    planck=2*H*nu**3/C**2/np.expm1(H*nu/(theta*ME*C**2))
    np.testing.assert_allclose(alpha*planck,j,rtol=1e-10,atol=0)
    f0=2.011*np.exp(-19.78*X**(-.5175))-np.cos(39.89/np.sqrt(X))*np.exp(-70.16*X**(-.6))-.011*np.exp(-1.69/np.sqrt(X))
    f=f0+(.011*np.exp(-1.69/np.sqrt(X))-.003135*X**(4/3))*(.5+.5*np.tanh(10*np.log(.6648/np.sqrt(X))))
    rq=-ne*E**2*nc**2*sine**2/(ME*C*nu**3)*f*(kv(1,1/theta)/kv(2,1/theta)+6*theta)
    rv=2*ne*E**2*nc/(ME*C*nu**2)*cosine*(kv(0,1/theta)-.4379*np.log1p(1.3414*X**(-.7515)))/kv(2,1/theta)
    np.testing.assert_allclose(rho,[rq,0,rv],rtol=1e-11,atol=1e-35)

def test_unsupported():
    with pytest.raises(ValueError): native.polarized_thermal_fit(2.3e11,1e5,.005,30.,.5)
    with pytest.raises(ValueError): native.polarized_thermal_fit(2.3e11,1e5,10.,30.,1.)
    nc=E*30/(2*np.pi*ME*C)
    # Independent susceptibility integration disagrees even on the sign of
    # conversion at theta=10, harmonic 210, cosine=.5. Fail closed.
    with pytest.raises(ValueError,match="Faraday conversion region"):
        native.polarized_thermal_fit(nc*210,1.,10.,30.,.5)

def test_independent_harmonic_probe():
    import json
    from pathlib import Path
    fixture=json.loads((Path(__file__).resolve().parents[1]/"fixtures"/"polarized_harmonic_probe.json").read_text())
    for case in fixture["cases"]:
        B=10; ne=1e4
        nc=E*B/(2*np.pi*ME*C);nu=nc*case["ratio"]
        X=4.5*case["ratio"]/(np.sqrt(1-case["cosine"]**2)*case["theta"]**2)
        if X<20:
            # Historical independent emissivity result remains in the fixture;
            # full-Stokes state is now rejected owing to Faraday uncertainty.
            with pytest.raises(ValueError,match="Faraday conversion region"):
                native.polarized_thermal_fit(nu,ne,case["theta"],B,case["cosine"])
            continue
        j,_,_=native.polarized_thermal_fit(nu,ne,case["theta"],B,case["cosine"])
        actual=np.asarray(j)[[0,1,3]]/(ne*E**2*nc/C)
        np.testing.assert_allclose(actual,case["J"],rtol=.15,atol=0.)
        assert case["max_relative_quadrature_change"]<.001