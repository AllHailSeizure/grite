"""Verify/compact actual SANE path diagnostic outputs; no physics-domain gate."""
import argparse
from collections import Counter,defaultdict
import gzip,hashlib,json,math
from pathlib import Path
import numpy as np


def sha(path):
    with Path(path).open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def verify_study(study,geom):
    c=study["counts"]
    # Auxiliary tallies deliberately overlap base classes.
    base=[k for k in c if k in ("off_domain","admitted_provisional","declared_sigma_mask",
           "no_native_sample","invalid_primitives","fluid_reconstruction_failure","invalid_frequency",
           "zero_magnetic_field","unresolved_null_field","invalid_magnetic_norm","invalid_plasma_state")]
    assert set(base)<=set(c)
    assert math.isclose(sum(c[k]["affine_length"] for k in base),
                        geom["emitting_affine_length"],rel_tol=2e-12)
    def count(k):
        return c.get(k,{}).get("count",0)
    assert count("off_domain")==count("off_domain_point_bound")+count("off_domain_bound_missing")
    assert count("off_domain_point_bound")==count("candidate_high_harmonic_point_bound")+count("off_domain_faraday_unresolved_despite_point_bound")
    if "sampled_candidate_signed_rho_V_asymptote" in study:
        assert abs(study["sampled_candidate_signed_rho_V_asymptote"]) <= study["sampled_candidate_abs_faraday_asymptote"][1]*(1+1e-12)
    return sum(count(k) for k in base)


def verify_direct(probes):
    out=[]
    for p in probes:
        assert len(p["variants"])==5
        assert all("rho" in v for v in p["variants"])
        ref=np.asarray(p["reference"])
        assert np.all(np.isfinite(ref)) and np.all(ref!=0)
        actual=max(float(np.max(abs(np.asarray(v["rho"])/ref-1))) for v in p["variants"])
        assert math.isclose(actual,p["reference_change"],rel_tol=1e-8,abs_tol=1e-16)
        assert actual<1e-6
        out.append(p)
    return out


def compact(report,refinement,raw):
    d=json.loads(Path(report).read_text());r=json.loads(Path(refinement).read_text())
    assert len(d["rays"])==9 and len(r["rays"])==2
    assert d["snapshot_sha256"]=="c2d1dfdc8c92320ec77d22953f55c2b5d71b685496f5199c73a1280f20a0d537"
    rg=d["camera"]["r_g_cm"];fine=defaultdict(list);mask=Counter();flags=Counter();missing=Counter()
    raw_count=Counter()
    for line in gzip.open(raw,"rt",encoding="utf-8"):
        s=json.loads(line);raw_count[s["ray"]]+=1
        mask[s["class"]]+=1;flags.update(s.get("flags",[]))
        if "rho_asymptote_cm1" in s:
            dl=s["affine_width_M"]*rg*s["omega"]
            fine[s["ray"]].append([x*dl for x in s["rho_asymptote_cm1"]])
        if "bound_error" in s:
            if abs(s["cosine"])<.01:missing["near_equator_abs_cosine_lt_.01"]+=1
            if abs(s["cosine"])>.99:missing["near_axis_abs_cosine_gt_.99"]+=1
            if s["theta"]<.001 or s["theta"]>100:missing["theta_outside"]+=1
            if s["ratio"]<1 or s["ratio"]>1e13:missing["ratio_outside"]+=1
            if s["nu_over_plasma"]<100:missing["weak_dispersion"]+=1
    summary=dict(scope="sampled pointwise path diagnostics, no interval certificate or native image",
                 original_snapshot_sha256=d["snapshot_sha256"],original_snapshot_bytes=d["source_bytes"],
                 report_sha256=sha(report),raw_gzip_sha256=sha(raw),refinement_sha256=sha(refinement),
                 camera=d["camera"],reference_intensity_scale_cgs=d["reference_intensity_scale_cgs"],
                 fine_class_counts=dict(mask),fine_overlapping_flags=dict(flags),
                 overlapping_missing_bound_domains=dict(missing),
                 fine_raw_sample_total=sum(mask.values()),rays=[],targeted_refinements=[])
    probes=[];total_counts=Counter()
    for x in d["rays"]:
        name=x["name"];g=x["geometry"]
        for s in x["studies"]:
            n=verify_study(s,g)
        f=x["studies"][-1]
        assert n==raw_count[name]
        abs_depth=[math.fsum(abs(v[i]) for v in fine[name]) for i in range(2)]
        signed_V=math.fsum(v[1] for v in fine[name])
        np.testing.assert_allclose(abs_depth,f["sampled_candidate_abs_faraday_asymptote"],rtol=1e-12,atol=0.)
        assert abs(signed_V)<=abs_depth[1]*(1+1e-12)
        if "sampled_candidate_signed_rho_V_asymptote" in f:
            assert math.isclose(signed_V,f["sampled_candidate_signed_rho_V_asymptote"],rel_tol=1e-12)
        probes+=verify_direct(f["direct_faraday_checks"])
        total_counts.update({k:v["count"] for k,v in f["counts"].items()})
        entry=dict(name=name,alpha_M=x["alpha_M"],beta_M=x["beta_M"],geometry=g,
                   fine_counts=f["counts"],sampled_candidate_signed_rho_V=signed_V,
                   studies=[{k:s[k] for k in ("sample_cap_M","sampled_all_available_point_bounds",
                       "sampled_candidate_high_harmonic_point_bounds","sampled_candidate_abs_faraday_asymptote")}
                       for s in x["studies"]])
        if "tight_geometry" in x:
            verify_study(x["tight_geometry_fine_sample"],x["tight_geometry"])
            entry["tight_geometry"]=x["tight_geometry"]
            entry["tight_geometry_fine_sample"]={k:x["tight_geometry_fine_sample"][k] for k in
                ("sampled_candidate_high_harmonic_point_bounds","sampled_candidate_abs_faraday_asymptote")}
        summary["rays"].append(entry)
    summary["fine_base_and_auxiliary_counts"]=dict(total_counts)
    def reduce_study(s):
        return {k:s[k] for k in ("sample_cap_M","inner_sample_cap_M",
           "sampled_all_available_point_bounds","sampled_candidate_high_harmonic_point_bounds",
           "sampled_candidate_abs_faraday_asymptote","sampled_candidate_signed_rho_V_asymptote")}
    for x in r["rays"]:
        for s in x["studies"]:
            verify_study(s,x["geometry"])
        verify_study(x["tight_geometry_refined"],x["tight_geometry"])
        probes+=verify_direct(x["studies"][-1]["direct_faraday_checks"])
        summary["targeted_refinements"].append(dict(name=x["name"],geometry=x["geometry"],
             tight_geometry=x["tight_geometry"],studies=[reduce_study(s) for s in x["studies"]],
             tight_geometry_refined=reduce_study(x["tight_geometry_refined"])))
    summary["direct_checks"]=dict(count=len(probes),max_variant_relative=max(p["reference_change"] for p in probes),
        max_asymptote_relative=[max(p["asymptote_relative_error"][i] for p in probes) for i in range(2)])
    return summary


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("report");p.add_argument("targeted_refinement");p.add_argument("raw_gzip");p.add_argument("output")
    a=p.parse_args()
    out=compact(a.report,a.targeted_refinement,a.raw_gzip)
    Path(a.output).write_text(json.dumps(out,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    print("Verified",len(out["rays"]),"complete paths,",out["fine_raw_sample_total"],"finest samples,",
          out["direct_checks"]["count"],"direct top-contribution checks")
