"""Verify the finite inequalities in lattice.pdf. Run with python -B."""

from pathlib import Path
import json
import sys

top = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(top / "rounding"), str(top)]
import weighted
import projection
import shift
from even_check import check

if __name__ == "__main__":
    for name in ("n", "r", "z"):
        weighted.run(name)
    projection.main(paper=True)
    shift.fourier(paper=True)
    check(json.loads((top / "even.json").read_text()))
    print("All certificate inequalities in lattice.pdf passed.")
