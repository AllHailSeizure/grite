"""Independent scipy augmented-expm and closed-form published Table 1 controls.

Prather et al. (2023), Eq. 1 and Table 1, arXiv:2303.12004.
The paper's synthetic rows are mathematically valid but nonpassive; the
formal domain is explicit and is not usable as a physical plasma model.
"""
import numpy as np
import pytest
from scipy.linalg import expm
native = pytest.importorskip("grite_reference.ks._native")

def oracle(j, alpha, rho, s, incident):
    ai,aq,au,av=alpha
    rq,ru,rv=rho
    # Independent construction from the symmetric dichroism and
    # antisymmetric cross-product generator acting on the Poincare sphere.
    generator=np.zeros((5,5))
    generator[:4,:4]=-ai*np.eye(4)
    generator[0,1:4]=-np.array(alpha[1:])
    generator[1:4,0]=-np.array(alpha[1:])
    generator[1:4,1:4]+=np.array([[0,-rv,ru],[rv,0,-rq],[-ru,rq,0]])
    generator[:4,4]=j
    return (expm(s*generator)@np.r_[incident,1])[:4]

@pytest.mark.parametrize("s",[1e-8,.01,.1,1.,10.])
@pytest.mark.parametrize("j,alpha,rho",[
    ([2,1,0,0],[1,1.2,0,0],[0,0,0]),
    ([0,.1,.1,.1],[0,0,0,0],[10,0,-4]),
])
def test_prather_analytic(s,j,alpha,rho):
    expected=oracle(j,alpha,rho,s,np.zeros(4))
    got=native.integrate_polarized_slab(j,alpha,rho,s,[0]*4,True)
    np.testing.assert_allclose(got,expected,rtol=5e-12,atol=5e-14)

def test_independent_mixed():
    rng=np.random.default_rng(28)
    for _ in range(80):
        j=np.r_[1.,rng.normal(size=3)*.1]
        alpha=np.r_[1.2,rng.normal(size=3)*.1]
        rho=rng.normal(size=3)*10
        incident=np.r_[1.,rng.normal(size=3)*.1]
        s=10**rng.uniform(-5,1)
        expected=oracle(j,alpha,rho,s,incident)
        got=native.integrate_polarized_slab(j,alpha,rho,s,incident,False)
        np.testing.assert_allclose(got,expected,rtol=2e-10,atol=5e-12)

def test_reject_unphysical():
    with pytest.raises(ValueError):
        native.integrate_polarized_slab([2,1,0,0],[1,1.2,0,0],[0,0,0],1,[0]*4,False)


def test_noncommuting_domain_rejects():
    with pytest.raises(RuntimeError):
        native.integrate_polarized_slab([1,0,0,0],[1,1,0,0],[0,0,1],20,[0]*4,False)
