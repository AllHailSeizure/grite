"""Independent numerical reference replay; not a fit-error certification."""
import importlib.util
import json
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[3]
PATH = ROOT / "validation/tools/faraday_contour.py"
spec = importlib.util.spec_from_file_location("faraday_contour", PATH)
reference = importlib.util.module_from_spec(spec)
spec.loader.exec_module(reference)
CASES = [json.loads(line) for line in
         (ROOT / "validation/python/fixtures/faraday_contour.jsonl").read_text().splitlines()]


def test_independent_reference_replays():
    for row in CASES:
        angle, cutoff = row["runs"][-1][:2]
        numerical = reference.pair(row["theta"], row["ratio"], row["cosine"], angle, cutoff)
        np.testing.assert_allclose(numerical[:2], row["reference"], rtol=1e-7, atol=0)
        assert row["max_relative_run_change"] < 1e-8
    high = next(row for row in CASES if row["ratio"] == 1e8)
    # Analytic high-frequency polarization/rotation independently anchors signs.
    np.testing.assert_allclose(high["reference"], high["asymptotic"], rtol=1e-6, atol=0)
    crossing = next(row for row in CASES if row["ratio"] == 210)
    assert crossing["reference"][0] < 0 < crossing["fit"][0]


def test_native_admitted_probe_signs_and_guard():
    native = pytest.importorskip("grite_reference.ks._native")
    e, me, c = 4.80320425e-10, 9.1093837015e-28, 2.99792458e10
    for row in CASES:
        theta, ratio, cosine = row["theta"], row["ratio"], row["cosine"]
        nu = ratio * e * 30 / (2*np.pi*me*c)
        if row["X"] < 20 or not 3 <= theta <= 100 or not 100 <= ratio <= 1e6:
            with pytest.raises(ValueError):
                native.polarized_thermal_fit(nu, 1., theta, 30., cosine)
            continue
        _, _, rho = native.polarized_thermal_fit(nu, 1., theta, 30., cosine)
        assert np.sign(rho[0]) == np.sign(row["reference"][0])
        assert np.sign(rho[2]) == np.sign(row["reference"][1])
        # Do not convert the observed fit residuals into a passing error
        # tolerance after seeing the data. The full-domain issue stays open.

def test_extended_independent_reference_controls():
    fixtures=ROOT / "validation/python/fixtures"
    grid=[json.loads(line) for line in (fixtures/"faraday-grid.jsonl").read_text().splitlines()]
    holdout=[json.loads(line) for line in (fixtures/"faraday-holdout.jsonl").read_text().splitlines()]
    refinement=json.loads((fixtures/"faraday-holdout-refinement.json").read_text())
    assert len(grid)==159 and len(holdout)==128
    failed_initial=[row for row in holdout if row["max_relative_run_change"]>=1e-6]
    assert len(failed_initial)==1 and failed_initial[0]==refinement["original"]
    assert refinement["max_relative_run_change"]<1e-8
    for row in grid+holdout:
        ref=refinement["reference"] if row==refinement["original"] else row["reference"]
        assert not row["warnings"]
        assert row["X"]>=20
        assert np.all(np.sign(ref)==np.sign(row["fit"]))
    # Recompute the initially nonconvergent point at the refined cutoff,
    # rather than silently dropping it or claiming the short run passed.
    row=refinement["original"]
    actual=reference.pair(row["theta"],row["ratio"],row["cosine"],.1,40000)
    np.testing.assert_allclose(actual[:2],refinement["reference"],rtol=1e-7,atol=0)


def test_native_grid_and_direct_emission_probes():
    native=pytest.importorskip("grite_reference.ks._native")
    fixtures=ROOT / "validation/python/fixtures"
    report=json.loads((fixtures/"native-extended-coefficients.json").read_text())
    assert len(report["faraday"])==287 and len(report["emissivity"])==6
    e, me, c = 4.80320425e-10,9.1093837015e-28,2.99792458e10
    nc=e*30/(2*np.pi*me*c)
    for row in report["faraday"]:
        _,_,rho=native.polarized_thermal_fit(row["ratio"]*nc,1.,row["theta"],30.,row["cosine"])
        current=np.asarray(rho)[[0,2]]
        assert np.all(np.sign(current)==np.sign(row["reference"]))
        # Numerical reproduction of the observed native fit evaluation;
        # this is not a post-hoc physical accuracy tolerance.
        np.testing.assert_allclose(current,row["native"],rtol=1e-10,atol=0)
    for row in report["emissivity"]:
        j,alpha,_=native.polarized_thermal_fit(row["ratio"]*nc,1.,row["theta"],30.,row["cosine"])
        # Apply the already-established 15% independent harmonic-probe
        # tolerance from test_polarized_synchrotron.py to these new states.
        np.testing.assert_allclose(np.asarray(j)[[0,1,3]],row["j_reference"],rtol=.15,atol=0)
        np.testing.assert_allclose(np.asarray(alpha)[[0,1,3]],row["alpha_reference"],rtol=.15,atol=0)
