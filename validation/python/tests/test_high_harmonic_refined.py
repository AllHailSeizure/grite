"""Pointwise research controls; no production admission or ray certificates."""
import itertools
import json
import math
import sys
from pathlib import Path

import mpmath as mp
import numpy as np
import pytest
from scipy.special import kve

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT/"validation/tools"))
from high_harmonic_bounds_refined import log_bounds_refined, log_k2_lower
from high_harmonic_bounds import E, ME, C_LIGHT, log_bounds
from thermal_table_reference import evaluate

FIXTURES = ROOT/"validation/python/fixtures"


def test_contour_kernel_independent_high_precision():
    # Direct integer-order Bessel evaluation, including small-q and near-equator.
    with mp.workdps(70):
        for n, g, c, mu in itertools.product(
                [1, 7, 100], [1.01, 3., 20.], [.00001, .1, .55, .95], [-.8, .2, .9]):
            g, c, mu = map(mp.mpf, (g,c,mu))
            beta = mp.sqrt(1-1/g**2)
            s = mp.sqrt(1-c*c)
            y = beta*mu-c
            d = s*s-c*y
            ratio = n/(g*d)
            N = beta*mp.sqrt(1-mu*mu)
            q = N*s/d
            delta = mp.sqrt(1-q*q)
            nd = n*delta
            assert nd >= ratio*s
            F = min(1, mp.sqrt(mp.pi/(8*nd)))
            exp = mp.exp(-n*(mp.atanh(delta)-delta))
            J = mp.besselj(n,n*q)
            D = (mp.besselj(n-1,n*q)-mp.besselj(n+1,n*q))/2
            assert abs(J) <= F*exp
            assert abs(N*D) <= d/s*(mp.pi/(4*nd)+delta*F)*exp


def test_positive_normalizer_lower():
    for theta in np.geomspace(.001,100,301):
        assert log_k2_lower(theta,1024) < np.log(kve(2,1/theta))
    with mp.workdps(70):
        for theta in [.001,.1,1.,100.]:
            x = 1/mp.mpf(theta)
            assert log_k2_lower(theta,1024) < mp.log(mp.exp(x)*mp.besselk(2,x))


def test_refined_bound_against_independent_direct_harmonics():
    rows = json.loads((FIXTURES/"high-harmonic-diagnostics.json").read_text())["direct_emission"]
    assert len(rows) == 27
    for row in rows:
        args = (row["theta"],row["ratio"],math.cos(math.radians(row["angle"])),row["nu"],row["ne"])
        fine = row["direct"][-1]
        reference = np.log([fine["j"],fine["alpha"]])
        for n,m in [(128,32),(256,64),(512,128),(1024,256)]:
            result = np.array(log_bounds_refined(*args,n,m))
            assert np.all(result >= reference)
            assert np.all(result <= log_bounds(*args))
    cases = json.loads((FIXTURES/"polarized_harmonic_probe.json").read_text())["cases"]
    nu_c = E*10/(2*np.pi*ME*C_LIGHT)
    for case in cases:
        r = case["ratio"]
        j = case["J"][0]*1e4*E*E*nu_c/C_LIGHT
        assert log_bounds_refined(case["theta"],r,case["cosine"],r*nu_c,1e4)[0] >= math.log(j)


@pytest.mark.parametrize("theta,ratio,cosine",[(.2,30.,1e-5),(1.,100.,.001)])
def test_near_equatorial_direct_controls(theta,ratio,cosine):
    # The old diagnostic rejects these states. Compare independent direct
    # harmonic sums at two orders/tails, not a fit extrapolation.
    angle = math.degrees(math.acos(cosine))
    b, ne = 30., 1.
    nu = ratio*E*b/(2*math.pi*ME*C_LIGHT)
    coarse = np.array(evaluate(theta,ratio,angle,64,100,b,ne)[:2])
    fine = np.array(evaluate(theta,ratio,angle,128,160,b,ne)[:2])
    assert np.all(fine > 0)
    np.testing.assert_allclose(coarse, fine, rtol=1e-4, atol=0.)
    assert np.all(log_bounds_refined(theta,ratio,cosine,nu,ne) >= np.log(fine))
    assert log_bounds_refined(theta,ratio,-cosine,nu,ne) == log_bounds_refined(theta,ratio,cosine,nu,ne)


def test_refined_bound_rejects_unsupported_and_invalid_controls():
    for c in [0., 1e-7, 1., float("nan")]:
        with pytest.raises(ValueError):
            log_bounds_refined(.2,100.,c,1e10,1.)
    with pytest.raises(ValueError):
        log_bounds_refined(.2,100.,.5,1e10,1e30)
    for n in [0,1.5,True,4097]:
        with pytest.raises(ValueError):
            log_bounds_refined(.2,100.,.5,1e10,1.,gamma_bins=n)


def test_frozen_riaf_cold_diagnostic_points():
    data = json.loads((FIXTURES/"m87-riaf-cold-bound-probes.json").read_text())
    assert len(data["rows"]) == 27
    for row in data["rows"]:
        args = [row[k] for k in ("theta","ratio","cosine","nu","ne")]
        actual = log_bounds_refined(*args, data["gamma_bins"],data["resonance_bins"])
        np.testing.assert_allclose(actual,row["refined"],rtol=1e-11,atol=1e-10)
        np.testing.assert_allclose(log_bounds(*args),row["old"],rtol=1e-11,atol=1e-10)
        assert actual[0] < row["old"][0]
        # Each sampled point is a local upper envelope; not a path bound.
        assert row["ds"] > 0 and row["omega"] > 0
