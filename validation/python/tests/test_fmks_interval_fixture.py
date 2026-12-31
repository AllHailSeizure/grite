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
