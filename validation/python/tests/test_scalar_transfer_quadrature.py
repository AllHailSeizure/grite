"""Independent scalar-map controls, no production tracking or root proof."""
import math
from pathlib import Path
import sys

import numpy as np
import pytest
from scipy.integrate import quad

sys.path.insert(0,str(Path(__file__).resolve().parents[3]/"validation/tools"))
from scalar_transfer_quadrature import integrate_maps


def run(sample, edges, **kwargs):
    opts=dict(max_panel=1.,rtol=1e-8,atol_source=1e-12,atol_tau=1e-12)
    opts.update(kwargs)
    return integrate_maps(sample, edges, **opts)


def test_slab_and_vacuum():
    r=run(lambda t:(2.,.3),[0,4])
    assert r.tau == pytest.approx(1.2,rel=1e-13)
    assert r.source == pytest.approx(2/.3*-math.expm1(-1.2),rel=1e-10)
    v=run(lambda t:(0.,0.),[0,1])
    assert (v.source,v.tau)==(0,0)


def test_smooth_variable_source_and_opacity():
    # Independent analytic opacity integral and scipy QUADPACK source integral.
    def j(t):return 0.2+math.sin(t)**2
    def k(t):return .1+.25*t*t
    ref=quad(lambda t:j(t)*math.exp(-(.1*t+.25*t**3/3)),0,3,epsabs=1e-13,epsrel=1e-13)[0]
    ref_tau=.1*3+.25*3**3/3
    for cap in (1.,.5):
        r=run(lambda t:(j(t),k(t)),[0,3],max_panel=cap)
        assert r.source == pytest.approx(ref,rel=2e-9)
        assert r.tau == pytest.approx(ref_tau,rel=2e-12)


def test_narrow_disjoint_slabs_ordered_transfer():
    # Artificial material interfaces must be provided; the narrow second slab
    # would be missed by a coarse quadrature not informed of its boundaries.
    slabs=[(.2,.3,2.,.4),(.8,.800001,3e4,5e4)]
    def sample(t):
        for a,b,j,k in slabs:
            if a<t<b:return j,k
        return 0.,0.
    edges=[0.,.2,.3,.8,.800001,1.]
    r=run(sample,edges)
    J=tau=0.
    for a,b,j,k in slabs:
        J += math.exp(-tau)*j/k*-math.expm1(-k*(b-a))
        tau += k*(b-a)
    assert r.source == pytest.approx(J,rel=1e-10)
    assert r.tau == pytest.approx(tau,rel=1e-12)


def test_explicit_continuous_kink_controls():
    # Centre-stencil transition surrogate: source continuous but derivative jumps.
    root=.3141592653
    def j(t):return 1+500*abs(t-root)
    r=run(lambda t:(j(t),.2),[0.,root,1.])
    ref=quad(lambda t:j(t)*math.exp(-.2*t),0,1,points=[root],epsabs=1e-12)[0]
    assert r.source == pytest.approx(ref,rel=1e-10)


def test_bad_controls_and_exhausted_budget_reject():
    with pytest.raises(ValueError):run(lambda t:(1.,1.),[0.,0.])
    for bad in [(-1.,0.),(0.,-1.),(float("nan"),1.)]:
        with pytest.raises(ValueError):run(lambda t:bad,[0,1])
    with pytest.raises(RuntimeError,match="budget"):
        run(lambda t:(1.,1.),[0,3],max_panels=1)
    with pytest.raises(RuntimeError,match="unresolved"):
        run(lambda t:(math.exp(10*t),math.exp(10*t)),[0,1],max_depth=0,rtol=1e-12)


def test_recorded_external_stencil_replay_diagnostic():
    # Audit the frozen report schema and its stated observations. This test
    # does not rerun the external HDF5 or establish full-image convergence.
    import json
    path=Path(__file__).resolve().parents[1]/"fixtures/mad-scalar-stencil-diagnostics.json"
    record=json.loads(path.read_text())
    assert record["snapshot_sha256"]=="970c20083689e64addda326d9c6c0c7f143852779a45c0fc471fb6ffaae2fd10"
    assert record["engine_revision"]=="a006095c3b22a8c85a4d9cbf9d91df6c28046392"
    assert [(r["row"],r["col"]) for r in record["rays"]]==[(35,24),(22,24),(32,32)]
    assert sum(len(r["sigma_crossings"]) for r in record["rays"])==16
    for row,count in zip(record["rays"],(118,440,80)):
        assert all(x["sigma_switch"] for x in row["sigma_crossings"])
        assert row["normalized_null_max"]<3e-11
        assert sum(x["fine"] for x in row["cell_inventory"])==count
        assert all(x["coarse"]==x["fine"] for x in row["cell_inventory"])
        assert len(row["independent_ode"])==2 and len(row["embedded_maps"])==4
        assert max(abs(x["relative_I"]) for x in row["embedded_maps"])<1e-6
        assert max(abs(x["relative_tau"]) for x in row["embedded_maps"])<1e-6
        assert all(x["tau"]<.46 for x in row["embedded_maps"])


def test_thick_panel_does_not_falsely_pass_both_rules():
    # Both unsplit positive Gaussian rules miss the exponential near the
    # left boundary (review counterexample). Guard subinterval optical depth,
    # independent of the embedded source error indicator.
    r=run(lambda t:(1.,10000.),[0.,1.],max_panel_tau=1.)
    assert r.tau == pytest.approx(10000.,rel=1e-12)
    assert r.source == pytest.approx(1e-4,rel=1e-8,abs=1e-12)
    with pytest.raises(RuntimeError,match="budget"):
        run(lambda t:(1.,10000.),[0.,1.],max_panel_tau=1.,max_panels=32)


def test_native_scalar_fixture_reproduces_independent_controls():
    from generate_scalar_native_fixture import fixtures
    path = Path(__file__).resolve().parents[1]/"fixtures/scalar-native-cases.txt"
    rows = [line.split() for line in path.read_text().splitlines()]
    cases = list(fixtures())
    assert len(rows) == len(cases)
    for row, (name, sample, edges, ref) in zip(rows, cases):
        assert row[0] == name
        frozen_ref = list(map(float, row[1:3]))
        frozen_map = list(map(float, row[3:5]))
        assert frozen_ref == pytest.approx(ref, rel=1e-12, abs=1e-14)
        r = run(sample, edges)
        assert frozen_map == pytest.approx((r.source, r.tau), rel=2e-9, abs=1e-13)
        assert frozen_map == pytest.approx(ref, rel=2e-9, abs=1e-13)
