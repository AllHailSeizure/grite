"""Optional research bindings: explicit build opt-in and bounded-domain tests."""
import math

import numpy as np
import pytest

native = pytest.importorskip("grite_reference.ks._native")
pytestmark = pytest.mark.skipif(
    not hasattr(native, "_diagnostic_sigma_bounds"),
    reason="GRITE_BUILD_FMKS_DIAGNOSTICS is not enabled",
)


def make_medium(n2=4):
    grid = np.zeros((4,n2,8,8), dtype=float)
    grid[...,0] = 9.
    grid[...,1] = 1.
    grid[...,5] = 1.
    return native.GrmhdMedium(
        grid, "fmks", 0., .3, 0., 0., .82, 14., .5, 1.,
        4,n2,8,0.,0.,0.,.4,1./n2,math.pi/4,1.,math.exp(1.6),4./3.,
        native.Geometry(1.,0.,0.),6.5e9,3e25,10.,1.,1.,
    )


def test_binding_analytic_sigma_and_center_transitions():
    m=make_medium()
    origin=np.array([1.8,0.,0.])
    f=np.zeros((7,3)); f[0,0]=2.8
    d=native._diagnostic_grid_transitions(m,origin,f,1.,1e-8)
    assert not d["unresolved"]
    assert {(h["axis"],h["kind"],h["index"]) for h in d["hits"]} == {(0,0,i) for i in (1,2,3)}
    for t in (.1,.35,.5,.8):
        r=1.8+2.8*t
        a=1+2/r
        ref=a*(r*r-9)
        deriv=2.8*(2*r*a-2*(r*r-9)/(r*r))
        q=native._diagnostic_sigma_bounds(m,origin,f,t-1e-6,t+1e-6,False)
        assert not q["outside"] and not q["clipped"]
        assert q["derivative_valid"] and not q["branch_possible"]
        assert q["value"][0] <= ref <= q["value"][1]
        assert q["derivative"][0] <= deriv <= q["derivative"][1]


def test_binding_branch_value_hull_and_unsupported_grid_shape():
    m=make_medium()
    y=np.array([-3.,-.1,0.])
    f=np.zeros((7,3)); f[0,1]=.2
    q=native._diagnostic_sigma_bounds(m,y,f,.49,.51,False)
    assert q["branch_possible"] and not q["derivative_valid"]
    seam=native._diagnostic_grid_transitions(m,y,f,1.,1e-7)
    assert not seam["unresolved"] and len(seam["hits"])==1
    event=seam["hits"][0]
    assert (event["axis"],event["kind"],event["index"])==(2,3,0)
    assert event["unique"] and event["lo"]<=.5<=event["hi"]
    with pytest.raises(ValueError, match="grid layout"):
        native._diagnostic_sigma_bounds(make_medium(1),y,f,.1,.2,False)
    with pytest.raises(ValueError, match="dense sigma input"):
        native._diagnostic_sigma_bounds(m,y[:2],f,.1,.2,False)
