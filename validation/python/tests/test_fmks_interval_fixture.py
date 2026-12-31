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
