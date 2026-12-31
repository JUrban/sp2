"""Numerical choices for the inequality on the explicit Fourier pair."""

from fractions import Fraction as Q
from pathlib import Path
import sys
import json

here = Path(__file__).resolve().parent
physical_root = here.parent
pair_root = physical_root.parent / "thick" / "pair"
sys.path.insert(0, str(physical_root / "lens"))
import common

common.raw["R"] = json.loads((here / "gram.json").read_text())
common.gamma = Q(".0007398")
common.DSTAR = 69
common.E1 = Q(".0006")
common.C = 18000000000
common.L = 48
import sampling

sampling.Jmax = 192
