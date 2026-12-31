"""Replay the fixed 32x32 row 3, column 26 sigma-budget regression.

Requires the exact local training snapshot; does not download raw data or
change native production transfer. May also be run against the prior opt-in
binding to reproduce its budget rejection.
"""
import argparse
import hashlib
import json
from pathlib import Path

import replay_fmks_adaptive_rays as replay


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("snapshot",type=Path)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    with args.snapshot.open("rb") as h:
        actual=hashlib.file_digest(h,"sha256").hexdigest()
    if actual!=replay.SHA256:
        raise ValueError("snapshot SHA mismatch")
    native=replay.native_module()
    if not hasattr(native,"_diagnostic_adaptive_ray"):
        raise RuntimeError("compile with GRITE_BUILD_FMKS_DIAGNOSTICS=ON")
    dump=replay.read_dump(args.snapshot)
    dump.primitives.flags.writeable=False
    g=replay.Geometry(1.,dump.coords.a,0.)
    medium=replay.GrmhdMedium(replay.GrmhdPlasma(dump,g,mass_msun=6.5e9,
        m_unit_g=3.0000000000000013e25,r_high=10.000000000000002,r_low=1.,
        sigma_cut=1.,gamma_proton=5./3,gamma_electron=4./3))
    nm=replay.native_medium(medium)
    observer=replay.far_field_observer(g,1000.,163.,model="static")
    xs,ys,*_=replay.impact_parameter_grid(32,24.,1000.)
    rg=replay.gravitational_radius_cm_from_msun(6.5e9)
    replay.WORK=(native,nm,g,observer,xs,ys,replay.COARSE_FINE,rg)
    ray=replay.run((3,26))
    report=dict(scope="fixed training MAD sigma-budget regression, 32x32 pixel 3,26",
                snapshot_sha=actual,n=32,rays=[ray])
    report["failed_count"]=sum("error" in q for q in ray["results"])
    args.output.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    if report["failed_count"]:
        raise RuntimeError("diagnostic rejected one or more controls; see retained report")


if __name__=="__main__":
    main()
