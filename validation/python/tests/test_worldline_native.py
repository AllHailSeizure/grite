"""Cross-horizon native/reference integration and sequence parity."""

import numpy as np
import pytest

from grite_reference.bl.observer.observer import Event
from grite_reference.ks.camera import CartesianObserver
from grite_reference.ks.geometry import Geometry
from grite_reference.worldline import integrate_worldline
from grite_reference.transfer.backend import native_available

pytestmark = pytest.mark.skipif(not native_available(), reason="native extension is required")


def _initial():
    geometry = Geometry(1.0, 0.9)
    source = CartesianObserver.from_bl(Event(1.0, 0.9, 3.0, 1.1, 0.4), "infall")
    position = np.array([source.event.T, source.event.x, source.event.y, source.event.z])
    return geometry, source, position


@pytest.mark.parametrize("acceleration", [None, np.array([0., .01, 0., 0.]),
                                         lambda tau: np.array([0., .01 if tau > .5 else 0., 0., 0.])])
def test_native_worldline_matches_reference(acceleration):
    geometry, source, position = _initial()
    kw = dict(tetrad=source.frame[1:], tau_max=2.2, interior_margin=.6,
              sample_times=[.3, .7, 1.5658, 1.5660], max_step=.05,
              acceleration=acceleration, compute_tides=False)
    a = integrate_worldline(geometry, position, source.u, backend="python", **kw)
    b = integrate_worldline(geometry, position, source.u, backend="cpp", **kw)
    assert a.success and b.success
    assert a.stop == b.stop
    np.testing.assert_allclose(a.tau, b.tau, rtol=0, atol=2e-10)
    np.testing.assert_allclose(a.position, b.position, rtol=0, atol=2e-10)
    np.testing.assert_allclose(a.four_velocity, b.four_velocity, rtol=0, atol=2e-10)
    np.testing.assert_allclose(a.spatial_tetrad, b.spatial_tetrad, rtol=0, atol=2e-10)
    assert max(s.tetrad_error for s in b.samples) < 1e-11




@pytest.mark.parametrize("backend", ["python", "cpp"])
@pytest.mark.parametrize("fail_after", [0., .5])
def test_worldline_callback_failure_is_reported(backend, fail_after):
    geometry, source, position = _initial()

    def acceleration(tau):
        if tau > fail_after:
            raise ValueError("acceleration callback sentinel")
        return np.zeros(4)

    result = integrate_worldline(
        geometry, position, source.u, tetrad=source.frame[1:],
        tau_max=1., acceleration=acceleration, compute_tides=False, backend=backend,
        max_step=.1,
    )
    assert not result.success and result.stop == "failure"
    assert result.message == "acceleration callback sentinel"
    np.testing.assert_array_equal(result.tau, [0.])
    np.testing.assert_array_equal(result.position[0], position)


def test_native_long_regular_worldline_not_limited_by_ray_budget():
    result = integrate_worldline(
        Geometry(0.), [0., 6., 0., 0.], [1., 0., 0., 0.],
        tau_max=100., max_step=.005, sample_times=[50., 100.],
        compute_tides=False, backend="cpp",
    )
    assert result.success and result.stop == "tau_max"
    np.testing.assert_array_equal(result.tau, [0., 50., 100.])
    np.testing.assert_allclose(result.position, [[0., 6., 0., 0.],
                                              [50., 6., 0., 0.],
                                              [100., 6., 0., 0.]], rtol=0, atol=1e-10)
    assert max(s.tetrad_error for s in result.samples) < 1e-13
