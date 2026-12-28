"""A native history is the accepted trace, not a second Python solve."""

import math

import numpy as np
import pytest

from grite_reference.ks.backend import native_module, native_observer
from grite_reference.ks.camera import CartesianObserver
from grite_reference.bl.observer.observer import Event

pytest.importorskip("grite_reference.ks._native")


@pytest.mark.parametrize("scale", [1., 2.])
@pytest.mark.parametrize("outward", [True, False])
def test_native_history_uses_same_trace_and_finite_endpoint(outward, scale):
    camera = CartesianObserver.from_bl(Event(1., 0., 10.), "static")
    observer = native_observer(camera)
    direction = scale * np.asarray(camera.pointing(outward=outward))
    native = native_module()
    options = {"rtol": 1e-10, "atol": 1e-12, "sample_captured": True}
    plain = native.trace_observer(observer, direction, **options)
    recorded = native.trace_observer_history(observer, direction, **options)
    assert recorded["result"]["ray_class"] == plain["ray_class"]
    assert recorded["result"]["failure"] == plain["failure"]
    assert plain["ray_class"] == ("escaped" if outward else "captured")
    t, y = recorded["affine"], recorded["states"]
    assert t[0] == 0 and np.all(np.diff(t) > 0)
    assert y.shape == (len(t), 8) and len(t) > 1
    assert np.isfinite(y).all()
    np.testing.assert_allclose(y[0, :4], [camera.event.T, camera.event.x,
                                          camera.event.y, camera.event.z], atol=1e-14)
    radius = np.linalg.norm(y[-1, 1:4])
    # Schwarzschild outward handoff is 200 M, inward finite sampled
    # radius is 2 M + min(0.2, 0.5 * (10 M - 2 M)).
    assert radius == pytest.approx(200. if outward else 2.2, abs=1e-7)
    assert bool(recorded["asymptotic_tail_not_sampled"]) is outward
    if outward:
        assert 1.0 / recorded["result"]["E"] == pytest.approx(1.0 / math.sqrt(.8), rel=1e-10)


@pytest.mark.parametrize("direction", [[0., 0., 0.], [np.inf, 0., 0.]])
def test_invalid_direction_has_no_history(direction):
    camera = CartesianObserver.from_bl(Event(1., 0., 10.), "static")
    observer = native_observer(camera)
    native = native_module()
    if not np.isfinite(direction).all():
        # Both bindings reject nonfinite input during sequence conversion.
        with pytest.raises(ValueError):
            native.trace_observer(observer, direction)
        with pytest.raises(ValueError):
            native.trace_observer_history(observer, direction)
        return
    plain = native.trace_observer(observer, direction)
    recorded = native.trace_observer_history(observer, direction)
    assert recorded["result"]["ray_class"] == plain["ray_class"] == "unresolved"
    assert recorded["result"]["failure"] == plain["failure"]
    assert len(recorded["affine"]) == 0
    assert recorded["states"].shape == (0, 8)


def test_native_disc_history_preserves_hit_and_endpoint():
    camera = CartesianObserver.from_bl(Event(1., 0., 40., math.radians(75), 0.), "static")
    observer = native_observer(camera)
    direction = [-math.cos(.129), -math.sin(.129), 0.]
    native = native_module()
    args = (observer, direction, 1., 0., 15.)
    options = {"rtol": 1e-10, "atol": 1e-12}
    plain = native.trace_disc_observer(*args, **options)
    history = native.trace_disc_observer_history(*args, **options)
    assert history["result"] == plain
    assert plain["hit"] and plain["order"] == 1
    assert not history["contains_artificial_nudge"]
    t, y = history["affine"], history["states"]
    assert t[0] == 0 and np.all(np.diff(t) > 0)
    assert y.shape == (len(t), 8) and np.isfinite(y).all()
    assert y[-1, 3] == pytest.approx(0., abs=1e-9)
    assert np.linalg.norm(y[-1, 1:4]) == pytest.approx(plain["r"], abs=1e-8)
