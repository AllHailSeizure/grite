"""Independent original finite/infinity redshift parity control."""
from math import radians
import numpy as np
from grite_reference.bl.observer.observer import Event
from grite_reference.ks.backend import BACKEND_CPP, BACKEND_PYTHON
from grite_reference.ks.camera import CartesianObserver
from grite_reference.disc.disc import ThinDisc
from grite_reference.disc.observables import trace_disc_image

RTOL = 1e-10
ATOL = 1e-12

def _camera(a_star, theta_deg, r_o, model="static"):
    return CartesianObserver.from_bl(Event(1.0, a_star, r_o, radians(theta_deg), 0.0), model)


def _trace(a_star, theta_deg, r_o, size, half_width, backend):
    fov = 2.0 * np.arctan(half_width / r_o)
    camera = _camera(a_star, theta_deg, r_o)
    disc = ThinDisc(1.0, a_star, 20.0)
    return trace_disc_image(
        camera, disc, size, size, fov, rtol=RTOL, atol=ATOL, backend=backend
    )


def test_g_inf_filled_and_matches_between_backends():
    python_map = _trace(0.9, 45.0, 40.0, 8, 15.0, BACKEND_PYTHON)
    cpp_map = _trace(0.9, 45.0, 40.0, 8, 15.0, BACKEND_CPP)
    assert python_map.g_inf is not None and cpp_map.g_inf is not None
    both = python_map.hit & cpp_map.hit
    assert np.count_nonzero(both) > 0
    assert np.allclose(python_map.g_inf[both], cpp_map.g_inf[both], rtol=0.0, atol=1e-12)
