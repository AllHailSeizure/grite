"""Independent analytic scalar emitter boundaries for the reference solver."""
import math
import numpy as np
import pytest
from grite_reference.ks.geometry import Geometry
from grite_reference.transfer.fluid import FluidState,TransferCoefficients
from grite_reference.transfer.integrator import integrate_ray

class Medium:
    def __init__(self,j,alpha,slope=0):
        self.j,self.alpha,self.slope=j,alpha,slope
    def fluid_state(self,x,y,z):
        return FluidState(x,y,z,np.array([1.,0.,0.,0.]),n_e=1.)
    def coefficients(self,f,k_cov,nu_hz):
        return TransferCoefficients(self.j+self.slope*f.x,self.alpha)

def run(state,medium,**options):
    opts=dict(r_g_cm=1.,nu_obs_hz=1.,r_obs=100.,r_stop=0.,r_escape=100.,
              r_emit=10.,tau_cut=100.,lam_max=20.,backend="python")
    opts.update(options)
    return integrate_ray(Geometry(0.),np.array(state),np.array([1.,0.,0.,0.]),medium,**opts)

@pytest.mark.parametrize("x",[100.,1000.,1234.567])
@pytest.mark.parametrize("sub",[1,2,4,8,16,32])
def test_exact_cutoff_location(x,sub):
    ray=run([0.,x,0.,0.,-1.,1.,0.,0.],Medium(1e6,1e6),r_obs=x,r_escape=x,
            lam_max=x+10.,tau_cut=30.,n_sub=sub)
    assert ray.stop=="tau_cut" and ray.optical_depth==30.
    assert ray.r_min==pytest.approx(9.99997,abs=2e-9)
    assert ray.intensity_nu==pytest.approx(-math.expm1(-30.),rel=1e-11)

@pytest.mark.parametrize("sub",[1,2,4,8,16])
def test_grazing_double_crossing(sub):
    impact=9.99999995
    half=math.sqrt((10-impact)*(10+impact))
    state=[0.,2.,impact,0.,-1.,1.,0.,0.]
    obs=math.hypot(2.,impact)
    v=run(state,Medium(2.,0.,.1),r_obs=obs,r_escape=obs,lam_max=10.,n_sub=sub)
    a=run(state,Medium(1.,.1),r_obs=obs,r_escape=obs,lam_max=10.,n_sub=sub)
    assert v.intensity_nu==pytest.approx(4*half,rel=2e-7)
    assert a.optical_depth==pytest.approx(.2*half,rel=2e-7)
    assert a.intensity_nu==pytest.approx(-10*math.expm1(-.2*half),rel=2e-7)

@pytest.mark.parametrize("sub",[1,2,8])
def test_outgoing_emitter(sub):
    ray=run([0.,5.,0.,0.,-1.,-1.,0.,0.],Medium(1.,.1),n_sub=sub)
    assert ray.optical_depth==pytest.approx(.5,rel=1e-10)
    assert ray.intensity_nu==pytest.approx(-10*math.expm1(-.5),rel=1e-10)

def test_tiny_entering_camera_panel_not_escape():
    x=math.nextafter(1000.,math.inf)
    ray=run([0.,x,0.,0.,-1.,1.,0.,0.],Medium(1.,.1),r_obs=1000.,r_escape=1000.,
            r_emit=1000.,lam_max=1.)
    assert ray.stop=="affine_limit"
    assert ray.optical_depth==pytest.approx(.1,rel=1e-10)
