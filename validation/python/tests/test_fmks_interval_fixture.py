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
