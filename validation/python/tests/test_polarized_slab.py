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


def test_high_precision_dichroic_family():
    """Frozen dynamic-range grid: no rho, exact binary64 inputs, both branches.

    The independent 100-digit reference diagonalizes the 1+3 generator by
    projection rather than sharing the native compensated-cross implementation.
    Error is max component / max |reference component|, including tiny surviving
    modes; no global intensity-scale tolerance that could hide cancellation.
    """
    import math
    import mpmath as mp

    worst = 0.
    with mp.workdps(100):
        for axis, intensity in [((3., 4., 0.), 5.), ((7., 24., 0.), 25.), ((1., 2., 2.), 3.)]:
            for epsilon in [0., 2.**-30, 2.**-15]:
                # Perturb absorption, not the exactly passive source/incident.
                # A one-ulp margin on alpha_I is deliberately retained when needed.
                dvec = [axis[0], axis[1], axis[2] + epsilon]
                d = mp.sqrt(sum(mp.mpf(x)**2 for x in dvec))
                ai = float(d)
                if mp.mpf(ai) < d:
                    ai = math.nextafter(ai, math.inf)
                n = mp.matrix([mp.mpf(x)/d for x in dvec])
                for depth in [.125, 2., 50., 100.]:
                    path = depth/float(d)
                    L = mp.mpf(path)
                    for sign in [-1., 1.]:
                        for exponent in [-200, 0, 200]:
                            v = [math.ldexp(intensity, exponent), *(math.ldexp(sign*x, exponent) for x in axis)]
                            for source in [False, True]:
                                p = mp.matrix([mp.mpf(x) for x in v[1:]])
                                pp = sum(n[i]*p[i] for i in range(3))
                                perp = p-pp*n
                                ap, am = mp.mpf(ai)+d, mp.mpf(ai)-d
                                if source:
                                    def factor(a):
                                        return L if a == 0 else -mp.expm1(-a*L)/a
                                else:
                                    def factor(a):
                                        return mp.exp(-a*L)
                                plus = (mp.mpf(v[0])+pp)/2 * factor(ap)
                                minus = (mp.mpf(v[0])-pp)/2 * factor(am)
                                expected = [plus+minus, *((plus-minus)*n+factor(mp.mpf(ai))*perp)]
                                got = native.integrate_polarized_slab(v if source else [0.]*4, [ai, *dvec], [0.]*3, path, [0.]*4 if source else v, False)
                                denom = max(abs(x) for x in expected)
                                error = float(max(abs(mp.mpf(float(x))-y) for x,y in zip(got, expected))/denom)
                                worst = max(worst, error)
                                assert error < 5e-12, (axis, epsilon, depth, sign, exponent, source, error, got, [float(x) for x in expected])
    print(f"High-precision dichroic family: 432 controls; worst relative component error {worst:.6g}")
