"""Reproduce dense radial-event diagnostics for one frozen MAD camera ray.

Independent GRITE Python geodesic integration; no HDF5, native adapter or
observations required. The fixed spacetime/camera are from the frozen training
snapshot and camera candidate. Thresholds are manufactured for the grazing
dense segment, not fitted physical boundaries.
"""
from pathlib import Path
import argparse
import hashlib
import json
import numpy as np
import scipy
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar
from grite_reference.ks.camera import pinhole_view
from grite_reference.ks.geometry import Geometry, inverse_metric, kerr_radius
from grite_reference.ks.integrator import hamiltonian_rhs
from grite_reference.transfer.integrator import launch_state
from grite_reference.transfer.camera import far_field_observer, impact_parameter_grid, GOLD_HORIZON_GAP_M
from radial_bernstein import dense_component, radial_polynomial, isolate
from radial_interval import dense_component as interval_dense, radial_polynomial as interval_poly, isolate as interval_isolate

def run():
    g=Geometry(1.,.9375,0.)
    obs=far_field_observer(g,1000.,163.)
    xs,ys,*_=impact_parameter_grid(64,24.,1000.)
    row,col=22,24
    state0=launch_state(obs,pinhole_view(xs[row,col],ys[row,col]))
    def rhs(t,z):return -np.asarray(hamiltonian_rhs(g,*z[1:]))
    def cap(t,z):return kerr_radius(*z[1:4],g.a)-(g.outer_horizon()+GOLD_HORIZON_GAP_M)
    def escape(t,z):return kerr_radius(*z[1:4],g.a)-1000.
    cap.terminal=True;cap.direction=-1;escape.terminal=True;escape.direction=1
    sol=solve_ivp(rhs,(0,4000),state0,rtol=1e-11,atol=1e-13,max_step=2.,dense_output=True,events=(cap,escape),method="DOP853")
    if not sol.success or not len(sol.t_events[1]):raise RuntimeError("expected escaping ray")
    null=[]
    for z in sol.y.T:
        mat=inverse_metric(g,*z[1:4])*np.outer(z[4:],z[4:]);null.append(abs(mat.sum())/max(abs(mat).sum(),1e-300))
    records=[]
    for i,segment in enumerate(sol.sol.interpolants):
        a,b=segment.t_old,segment.t
        def rr(t):return kerr_radius(*sol.sol(t)[1:4],g.a)
        r0,r1=rr(a),rr(b)
        if not min(r0,r1)<6.:continue
        opt=minimize_scalar(rr,bounds=(a,b),method="bounded",options={"xatol":1e-12})
        depth=min(r0,r1)-opt.fun
        if depth<=1e-9 or opt.x-a<1e-8 or b-opt.x<1e-8:continue
        coords=[dense_component(segment.y_old[j],segment.F[:,j]) for j in (1,2,3)]
        icoords=[interval_dense(segment.y_old[j],segment.F[:,j]) for j in (1,2,3)]
        for fraction in (.5,1e-4):
            r=opt.fun+depth*fraction
            exact=isolate(radial_polynomial(*coords,g.a,r))
            interval=interval_isolate(interval_poly(*icoords,g.a,r))
            if exact.unresolved or interval.unresolved or len(exact.roots)!=2 or len(interval.roots)!=2:
                raise RuntimeError("grazing root diagnostic unresolved")
            if not all(a0.lo<=b0.lo<=b0.hi<=a0.hi for a0,b0 in zip(interval.roots,exact.roots)):
                raise RuntimeError("interval does not enclose oracle")
            sample=[rr(t)-r for t in np.linspace(a,b,13)]
            records.append(dict(index=i,segment=[float(a),float(b)],spin=g.a,dense_y_old=segment.y_old[1:4].tolist(),dense_F=segment.F[:,1:4].tolist(),threshold=float(r),
                depth=float(depth),relative_threshold_depth=fraction,native_sample_12_sign_crossings=int(sum(x*y<0 for x,y in zip(sample[:-1],sample[1:]))),
                exact_normalized_root_intervals=[[str(t.lo),str(t.hi)] for t in exact.roots],interval_roots=[[t.lo,t.hi] for t in interval.roots],interval_visited=interval.visited))
        break
    if len(records)!=2:raise RuntimeError("no grazing control")
    return dict(scope="Mathematical dense polynomial; manufactured thresholds, not physical ray accuracy",numpy=np.__version__,scipy=scipy.__version__,snapshot_sha256="970c20083689e64addda326d9c6c0c7f143852779a45c0fc471fb6ffaae2fd10",ray=[row,col],spin=g.a,camera_radius=1000.,fov_m=24.,inclination_deg=163.,rtol=1e-11,atol=1e-13,max_step=2.,null=float(max(null)),records=records)

if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("output",type=Path);args=ap.parse_args()
    args.output.write_text(json.dumps(run(),indent=2)+"\n")
    print(hashlib.sha256(args.output.read_bytes()).hexdigest())
