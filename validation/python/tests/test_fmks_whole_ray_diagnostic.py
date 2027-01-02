"""Opt-in selected-route whole-ray diagnostic, manufactured Schwarzschild controls."""
import math

import numpy as np
import pytest

native=pytest.importorskip("grite_reference.ks._native")
pytestmark=pytest.mark.skipif(
    not hasattr(native,"_diagnostic_adaptive_ray"),
    reason="whole-ray FMKS diagnostic opt-in not enabled",
)

R_OBS=math.exp(1.6)
R_STOP=3.0
NU=230e9
RG=9.6e14


def medium(vacuum=False):
    data=np.zeros((4,4,8,8),dtype=float)
    data[...,0]=9.
    data[...,1]=3.
    if vacuum:
        data[...,5]=10.
    else:
        data[...,7]=.01
    return native.GrmhdMedium(
        data,"fmks",0.,.3,0.,0.,.82,14.,.5,1.,
        4,4,8,0.,0.,0.,.4,.25,math.pi/4,1.,R_OBS,4./3.,
        native.Geometry(1.,0.,0.),6.5e9,3e25,10.,1.,1.,
    )


def radial_launch(*,outward_future=True):
    # Exact Schwarzschild ingoing KS radial covector, with static
    # observer-frequency normalization E=sqrt(1-2/r_obs), not a
    # numerical solution from the diagnostic implementation.
    theta,phi=1.3,.3
    unit=np.array([math.sin(theta)*math.cos(phi),math.sin(theta)*math.sin(phi),math.cos(theta)])
    e=math.sqrt(1-2/R_OBS)
    pr=e*(1+2/R_OBS)/(1-2/R_OBS) if outward_future else -e
    return np.r_[0.,R_OBS*unit,-e,pr*unit].tolist()


def args(state=None):
    return [radial_launch() if state is None else state,R_STOP,R_OBS,RG,NU,1e-8,.1,1e-7,1e-11,1e-13,.1]


def test_analytic_static_camera_launch_and_finite_bad_states():
    g=native.Geometry(1.,0.,0.)
    base=np.array(radial_launch())
    info=native._diagnostic_static_launch(g,base.tolist(),R_OBS)
    assert info["radius_error"]<=info["radius_tolerance"]
    assert info["normalized_null_residual"]<1e-13
    assert info["static_frequency_error"]<1e-13
    assert info["inward_radial_ratio"]>0.
    wrong_radius=base.copy();wrong_radius[1:4]*=1.001
    wrong_null=base.copy();wrong_null[5]+=.1
    scaled=base.copy();scaled[4:]*=2.
    backward=base.copy();backward[4:]*=-1.
    for bad,msg in [(wrong_radius,"camera radius"),(wrong_null,"not null"),(scaled,"unit static-camera"),
                    (backward,"future-directed"),(np.array(radial_launch(outward_future=False)),"camera-inward")]:
        with pytest.raises(ValueError,match=msg):
            native._diagnostic_static_launch(g,bad.tolist(),R_OBS)


def test_whole_ray_invalid_controls_fail_closed():
    m=medium()
    base=args()
    for i in range(1,len(base)):
        for value in (0.,-1.,math.inf,math.nan):
            bad=base.copy();bad[i]=value
            with pytest.raises((ValueError,RuntimeError),match="diagnostic (control|scope|domain)"):
                native._diagnostic_adaptive_ray(m,*bad)
    for i in range(8):
        bad=base.copy();bad[0]=base[0].copy();bad[0][i]=math.nan
        with pytest.raises(ValueError,match="nonfinite initial ray"):
            native._diagnostic_adaptive_ray(m,*bad)


def test_manufactured_legitimate_sigma_vacuum_and_terminal():
    r=native._diagnostic_adaptive_ray(medium(vacuum=True),*args())
    assert r["stop"]=="capture"
    exact=(R_OBS-R_STOP)/math.sqrt(1-2/R_OBS)
    assert r["terminal"]==pytest.approx(exact,rel=2e-9)
    assert r["source"]==r["tau"]==0.
    assert r["native_vacuum_samples"]>0 and r["route_vacuum"]>0
    assert r["native_fit_samples"]==0


def test_hot_thin_emitting_control_and_cutoff_reject():
    m=medium()
    coarse=args()
    r=native._diagnostic_adaptive_ray(m,*coarse)
    fine=coarse.copy();fine[5]=5e-9;fine[6]=.05;fine[7]=1e-8;fine[-1]=.05
    s=native._diagnostic_adaptive_ray(m,*fine)
    assert r["stop"]==s["stop"]=="capture"
    assert s["source"]>0 and 0<s["tau"]<25
    assert s["native_fit_samples"]>0
    assert r["source"]==pytest.approx(s["source"],rel=2e-6,abs=1e-14)
    assert r["tau"]==pytest.approx(s["tau"],rel=2e-6,abs=1e-10)
    # Explicit manufactured geometric-affine length-scale stress control.
    # No production cutoff or post-hoc clipping is enabled.
    thick=fine.copy();thick[3]*=26./s["tau"]
    with pytest.raises(RuntimeError,match="below-cutoff diagnostic scope"):
        native._diagnostic_adaptive_ray(m,*thick)


def test_fixed_actual_camera_launch_guard_across_selected_and_full16_grid():
    from grite_reference.ks.geometry import Geometry
    from grite_reference.ks.camera import pinhole_view
    from grite_reference.transfer.camera import far_field_observer, impact_parameter_grid
    from grite_reference.transfer.integrator import launch_state
    g=Geometry(1.,.9375,0.)
    ng=native.Geometry(1.,.9375,0.)
    observer=far_field_observer(g,1000.,163.,model="static")
    for n,rays in [(64,[(35,24),(22,24),(32,32)]),
                   (16,[(i,j) for i in range(16) for j in range(16)])]:
        xs,ys,*_=impact_parameter_grid(n,24.,1000.)
        for ray in rays:
            state=launch_state(observer,pinhole_view(xs[ray],ys[ray])).tolist()
            info=native._diagnostic_static_launch(ng,state,1000.)
            assert info["radius_error"]<=info["radius_tolerance"]
            assert info["normalized_null_residual"]<=256*np.finfo(float).eps
            assert info["static_frequency_error"]<=256*np.finfo(float).eps
            assert info["inward_radial_ratio"]>64*np.finfo(float).eps



def test_native_paired_ray_checkpoint_replay(tmp_path):
    # Actual opt-in native results must satisfy the journal schema, including
    # all interval/counter fields. No downloaded snapshot is needed.
    import shutil
    import sys
    from pathlib import Path
    sys.path.insert(0,str(Path(__file__).resolve().parents[2] / "tools"))
    from fmks_replay_checkpoint import Journal
    controls=[(1e-8,.1,1e-7,.1),(5e-9,.05,1e-8,.05)]
    tasks=[(0,0),(0,1)]
    manifest={"schema":1,"scope":"manufactured native paired-ray control"}

    def record(index):
        m=medium(vacuum=index==0)
        results=[]
        for tol,width,rtol,step in controls:
            q=native._diagnostic_adaptive_ray(
                m,radial_launch(),R_STOP,R_OBS,RG,NU,tol,width,rtol,1e-11,1e-13,step)
            # Timing is deliberately excluded from the independent equality.
            q.update(root_tol=tol,max_panel=width,rtol=rtol,max_ode_step=step,elapsed=0.)
            results.append(q)
        return dict(row=0,col=index,results=results)

    expected=[record(i) for i in range(2)]
    root=tmp_path/"native"
    with Journal(root,manifest,tasks,controls).open(resume=False) as j:
        j.append(record(0))
    fresh=tmp_path/"native-restored"
    shutil.copytree(root,fresh)
    with Journal(fresh,manifest,tasks,controls).open(resume=True) as j:
        assert j.rays==expected[:1]
        j.append(record(1))
        assert j.rays==expected
    assert expected[0]["results"][0]["source"]==0.
    assert expected[1]["results"][0]["source"]>0.
