"""Independent cold/high-harmonic research replay, never production routing."""
import itertools
import json
import math
import sys
from pathlib import Path

import mpmath as mp
import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/"validation/tools"))
from high_harmonic_bounds import log_bounds, density_from_plasma_frequency_ratio
from faraday_cold_scaled import pair_scaled, asymptotic_scaled
from thermal_table_reference import evaluate

DATA = json.loads((ROOT/"validation/python/fixtures/high-harmonic-diagnostics.json").read_text())


def test_harmonic_bessel_kernel_upper_bound():
    # Non-circular high-precision evaluations at explicitly resonant states.
    # Direct J_n and J'_n use mpmath, not the analytic envelope.
    with mp.workdps(70):
        for n,g,c,mu in itertools.product([1,7,100],[1.01,3,20],[.1,.55,.95],[-.8,.2,.9]):
            g,c,mu=map(mp.mpf,(g,c,mu))
            beta=mp.sqrt(1-1/g**2);s=mp.sqrt(1-c*c)
            R=n/(g*(1-beta*mu*c))
            N=beta*mp.sqrt(1-mu*mu);M=(c-beta*mu)/s
            z=R*g*N*s
            delta=mp.sqrt(1-(z/n)**2)
            lower=R/(s*g*g)/(1+2*c*c/(3*s*s*g*g))**2
            assert n*delta**3>=lower
            J=mp.besselj(n,z)
            dJ=(mp.besselj(n-1,z)-mp.besselj(n+1,z))/2
            exact=M*M*J*J+N*N*dJ*dJ
            upper=2*((1+c)/s)**2*mp.exp(-mp.mpf(2)/3*lower)
            assert 0<=exact<=upper


def test_scaled_bessel_normalization_lower_bound():
    with mp.workdps(70):
        for T in [.001,.003,.006,.01,.1,1.,3.,10.,100.]:
            x=1/mp.mpf(T)
            exact=mp.exp(x)*mp.besselk(2,x)
            lower=mp.exp(-1)*min(1,mp.sqrt(T))
            assert exact>=lower


def test_emissivity_bounds_and_reference_overlap():
    assert len(DATA["direct_emission"])==27
    for row in DATA["direct_emission"]:
        fine=row["direct"][-1]
        assert fine["j"]>0 and fine["alpha"]>0
        assert max(row["relative_change"])<.001
        bounds=log_bounds(row["theta"],row["ratio"],
                          math.cos(math.radians(row["angle"])),row["nu"],row["ne"])
        np.testing.assert_allclose(bounds,row["log_bounds"],rtol=1e-12,atol=1e-11)
        # A bound is not a fit. Finite converged direct numerical values
        # must lie beneath it; no minimum accuracy percentage implied.
        assert all(math.log(fine[k])<=b for k,b in zip(("j","alpha"),bounds))
    row=DATA["direct_emission"][0]
    j,a,*_=evaluate(row["theta"],row["ratio"],row["angle"],128,160,30.,row["ne"])
    np.testing.assert_allclose([j,a],[row["direct"][-1][k] for k in ("j","alpha")],rtol=1e-8,atol=0)
    assert len(DATA["faraday_overlap"])==17
    for row in DATA["faraday_overlap"]:
        assert row["relative_error"]<1e-8
    row=DATA["faraday_overlap"][-1]
    actual=pair_scaled(row["theta"],row["ratio"],row["cosine"],row["angle"],row["cutoff"])
    np.testing.assert_allclose(actual[:2],row["old"],rtol=1e-8,atol=0)


def test_high_harmonic_reference_cases():
    rows=DATA["faraday_high_harmonic"]
    assert len(rows)==131
    for row in rows:
        assert len(row["variants"])==5
        # The predeclared 1e-6 convergence gate was met at all 131
        # sampled states. This is not a uniform physical-fit error gate.
        assert all("result" in v for v in row["variants"])
        assert 0<=row["reference_change"]<1e-6
        assert np.all(np.isfinite(row["reference"]))
        assert np.all(np.isfinite(row["relative_error"]))
        assert np.all(np.sign(row["reference"])==np.sign(row["asymptote"]))
    for row in [rows[0],rows[3],rows[63],rows[-3],rows[-1]]:
        assert row["reference_change"]<1e-6
        actual=pair_scaled(row["theta"],row["ratio"],row["cosine"],
                           row["variants"][-1]["angle"],row["variants"][-1]["cutoff"])
        np.testing.assert_allclose(actual[:2],row["reference"],rtol=1e-7,atol=0)
        np.testing.assert_allclose(asymptotic_scaled(row["theta"],row["ratio"],row["cosine"]),
                                   row["asymptote"],rtol=1e-10,atol=0)


def test_sane_conditional_bound_and_fail_closed_domain():
    for row in DATA["sane_conditional_examples"]:
        ne=density_from_plasma_frequency_ratio(row["nu"],row["nu_over_plasma"])
        assert math.isclose(ne,row["ne"])
        bounds=log_bounds(row["theta"],row["ratio"],row["cosine"],row["nu"],ne)
        np.testing.assert_allclose(bounds,row["log_bounds"],rtol=1e-12,atol=1e-11)
        # These are explicit uniform slab illustrations, not proof for
        # every ray. Do not infer Faraday vanishing.
        assert np.all(np.isfinite(bounds))
        assert np.all(np.asarray(row["rho_Q_V_cm-1"])!=0.)
        np.testing.assert_allclose(np.asarray(row["rho_Q_V_cm-1"])*row["slab_path_cm"],
                                   row["rho_times_slab_path"],rtol=1e-13,atol=0.)
    with pytest.raises(ValueError):
        log_bounds(.01,1e8,0.,1e11,1.)
    with pytest.raises(ValueError):
        log_bounds(.01,1e8,.5,1e11,1e30)
    with pytest.raises(ValueError):
        log_bounds(.001,1e8,.5,1e20,1.)
    with pytest.raises(ValueError):
        pair_scaled(.001,float("inf"),.5)


def test_native_actual_off_domain_stays_unsupported():
    native=pytest.importorskip("grite_reference.ks._native")
    for row in DATA["sane_conditional_examples"]:
        e,me,c=4.80320425e-10,9.1093837015e-28,2.99792458e10
        B=row["nu"]*2*math.pi*me*c/(e*row["ratio"])
        with pytest.raises(ValueError,match=r"unsupported polarized thermal fit domain.*nu_hz=.*n_e_cm3=.*B_gauss="):
            native.polarized_thermal_fit(row["nu"],row["ne"],row["theta"],B,row["cosine"])
