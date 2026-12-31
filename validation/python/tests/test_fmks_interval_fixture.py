"""Reproduce the frozen independent high-precision fixture."""
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"tools"))
from generate_fmks_interval_fixture import rows


def test_independent_interval_fixture_reproduction():
    file=Path(__file__).resolve().parents[1]/"fixtures/interval-elementary-cases.txt"
    frozen=[(op,*map(float,values)) for op,*values in
            (line.split() for line in file.read_text().splitlines())]
    assert frozen==list(rows())


def test_recorded_bounded_replay_keeps_unresolved_branch_windows():
    import json
    path=Path(__file__).resolve().parents[1]/"fixtures/m87-fmks-bounded-replay-summary.json"
    record=json.loads(path.read_text())
    assert record["snapshot_sha256"]=="970c20083689e64addda326d9c6c0c7f143852779a45c0fc471fb6ffaae2fd10"
    assert record["full_report_sha256"]=="94e2065f16b3a10f31365d34c664538f37ad72a64e7c1ad52b83c190abe4e1ee"
    assert record["ray"]==[35,24] and record["segments"]==680
    assert record["grid_hits"]==933 and record["grid_unique"]==932
    assert sum(q["count"] for q in record["grid_hits_by_axis_kind"])==record["grid_hits"]
    assert len(record["grid_possible_not_unique"])==1
    assert len(record["grid_unresolved"])==4
    assert record["sigma_unresolved"]==record["grid_unresolved"]
    assert record["sigma_windows_raw"]==157
    assert len(record["sigma_windows_merged_same_segment"])==7
    for left,right in record["independent_principal_phi_at_unresolved_endpoints"]:
        assert left < -3.1415926 and right > 3.1415926


def test_independent_coefficient_bound_fixture_reproduction():
    from generate_fmks_coefficient_fixture import rows as coefficient_rows
    path=Path(__file__).resolve().parents[1]/"fixtures/fmks-coefficient-bounds.txt"
    frozen=[tuple(map(float,line.split())) for line in path.read_text().splitlines()]
    assert frozen==list(coefficient_rows())


def test_recorded_branch_replay_schema_and_counts():
    import json
    path=Path(__file__).resolve().parents[1]/"fixtures/m87-fmks-branch-replay-summary.json"
    record=json.loads(path.read_text())
    rays=record["ray_results"]
    assert record["snapshot_sha256"]=="970c20083689e64addda326d9c6c0c7f143852779a45c0fc471fb6ffaae2fd10"
    assert record["route_header_not_used_in_this_replay"] is True
    assert [r["ray"] for r in rays]==[[35,24],[22,24],[32,32]]
    assert [r["report_sha256"] for r in rays]==[
        "90acfab815e29fb9fc57bac06a4e0307c9c69597fe73932feb683615fa5697da",
        "9113e7fb2601e5286cf3a5505581051da3bd192ae13d12bce6d575b1351bf667",
        "9113e7fb2601e5286cf3a5505581051da3bd192ae13d12bce6d575b1351bf667"]
    assert all(not r["grid_unresolved"] and not r["sigma_unresolved"] for r in rays)
    assert [len(r["principal_branch_hits"]) for r in rays]==[4,1,4]
    assert all(h["unique"] and h["kind"]==3 and h["axis"]==2
               for r in rays for h in r["principal_branch_hits"])
    assert sum(q["count"] for r in rays for q in r["grid_hits_by_axis_kind"] if q["kind"]==0)==2707
    assert [len(r["sigma_windows_merged_same_segment"]) for r in rays]==[7,8,1]


def test_recorded_optimization_replay_preserves_interval_inventory():
    import json
    path=Path(__file__).resolve().parents[1]/"fixtures/m87-fmks-optimization-summary.json"
    record=json.loads(path.read_text())
    assert record["snapshot_sha256"]=="970c20083689e64addda326d9c6c0c7f143852779a45c0fc471fb6ffaae2fd10"
    assert record["guarded_replay_sha256"]=="705e6fd4fc1d6bc7025c373cbf369209503532cdf03bc24566abf84b464a5254"
    rows=record["fixed_path_rows"]
    assert [r["ray"] for r in rows]==[[35,24],[22,24],[32,32]]
    assert [r["grid_hits"] for r in rows]==[937,1031,752]
    assert [r["sigma_windows"] for r in rows]==[157,216,150]
    assert all(r["grid_unresolved"]==r["sigma_unresolved"]==0 for r in rows)
    assert all(set(r["exact_match_fields"])=={
        "terminal","segments","hits","sigma_windows","grid_unresolved","sigma_unresolved"} for r in rows)
    image=record["historical_exploratory_whole_image"]
    assert image["v9_sha256"]=="ba6cb9657d39285ca5e76ff14bd8eaf83b19c13eacff3fcb5b5940115d9a298e"
    assert image["rays"]==256 and image["failures_v9"]==image["failures_v6"]==0
    assert all(m["stop_mismatches"]==m["branch_possible"]==0 and m["branch_roots"]==347 for m in image["metrics"])
    assert all(m["source_L1_relative"]<3e-10 and m["tau_L1_relative"]<3e-10 for m in image["metrics"])


def test_recorded_whole_ray_replay_distinguishes_final_selected_and_full_evidence():
    import json
    path=Path(__file__).resolve().parents[1]/"fixtures/m87-fmks-whole-ray-summary.json"
    record=json.loads(path.read_text())
    assert record["snapshot_sha256"]=="970c20083689e64addda326d9c6c0c7f143852779a45c0fc471fb6ffaae2fd10"
    full=record["full16"]
    assert full["report_sha256"]=="25e4778c6386f066b974b043151b57d39cace5a9ce1bc4efed5cf2ff79670d2f"
    assert full["v12_report_sha256"]=="a3a6d231c260984269d96ab4d013e3340f82e9fa29c0c3b5f829680135ecfa68"
    assert full["n"]==16 and full["rays"]==256 and full["controls"]==512
    assert full["failed_count"]==full["stop_mismatches"]==0
    assert full["all_numerical_and_counter_fields_exact_match_to_v12"] is True
    assert full["source_L1_relative"]<3e-10 and full["tau_L1_relative"]<3e-10
    assert full["max_tau"]<.267
    assert full["max_mathematical_window_source_over_source_plus_tau_upper"]<5e-8
    assert full["max_mathematical_window_tau_over_tau"]<9e-8
    counts=full["counts"]
    assert counts["unique_samples"]==9888679
    assert counts["native_fit_samples"]+counts["native_vacuum_samples"]==counts["unique_samples"]
    assert counts["branch_roots"]==694 and counts["branch_possible"]==0
    assert counts["native_emission_point_checks"]==942039
    assert record["full_run_binding_sha256"]!=record["final_source_sha256"]["bindings/native.cpp"]
    assert record["full_run_replay_sha256"]!=record["final_source_sha256"]["validation/tools/replay_fmks_adaptive_rays.py"]
    selected=record["final_selected12"]
    assert selected["report_sha256"]=="ad1983c82ac51eec2bbba7e7f859f67d27e0e209947dcacea10b5a13801cad10"
    assert selected["v12_report_sha256"]=="bee2f9b06c307801e054b4db707604f431b83418197e04aaf464ca88df214ede"
    assert selected["rays"]==[[35,24],[22,24],[32,32]] and selected["controls"]==12
    assert selected["failed_count"]==0 and selected["all_numerical_and_counter_fields_exact_match_to_v12"] is True
    assert selected["historical_v12_max_independent_relative_source"]<6.1e-8
    assert selected["historical_v12_max_independent_relative_tau"]<1.026e-7


def test_recorded_sigma_budget_regression_keeps_independent_limits():
    import json
    path=Path(__file__).resolve().parents[1]/"fixtures/m87-fmks-sigma-budget-summary.json"
    record=json.loads(path.read_text())
    assert record["snapshot_sha256"]=="970c20083689e64addda326d9c6c0c7f143852779a45c0fc471fb6ffaae2fd10"
    prior=record["prior_failure"]
    assert prior["ray"]==[3,26] and prior["segment"]==126
    assert prior["initial_grid_evals"]==74 and prior["grid_hits"]==5
    assert prior["full_cache_entries"]+prior["component_cache_entries"]==20000
    assert prior["sigma_visits_at_failure"]==21382
    assert prior["error"]=="grid transition evaluation budget"
    p=record["finite_probes"]
    assert p["point_count"]==p["positive"]+p["negative"]==257
    assert p["wide_interval_count"]==p["wide_intervals_straddling_zero"]==64
    pair=record["corrected_pair"]
    assert pair["report_sha256"]=="9a3c8c5d00647b3c7ccadd48d68019011141fb10f3ca42caede8d0e78bba42c5"
    assert pair["failed_count"]==0 and pair["fine_fields_exact_match_prior"] is True
    assert pair["coarse"]["sigma_evals"]==33188<200000
    assert pair["coarse"]["grid_evals"]==11202
    assert pair["coarse"]["stop"]==pair["fine"]["stop"]=="escape"
    assert pair["source_relative_difference"]<4e-11 and pair["tau_relative_difference"]<1.2e-10
    assert record["selected12"]["all_12_numerical_and_counter_fields_exact_match"] is True
    assert record["selected12"]["report_sha256"]=="783a423490d725ed23e054a8fe7d47898f69a86b2701a56df7e8df9c59e89cc5"
