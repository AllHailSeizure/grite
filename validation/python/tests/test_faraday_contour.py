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
