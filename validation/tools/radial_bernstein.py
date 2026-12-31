"""Compatibility import for external research runners using the exact oracle."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"python"))
from grite_reference.radial_bernstein import (
    Q,RootInterval,Isolation,add,mul,dense_component,radial_polynomial,
    bernstein,split_half,variations,isolate,
)
