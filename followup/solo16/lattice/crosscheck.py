"""Second check for the finite inequalities in lattice.pdf."""

from pathlib import Path
import json
import sys

top = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(top / "rounding"), str(top)]
import weighted_cross
import estimates_cross
from even_cross import audit

if __name__ == "__main__":
    for name in ("n", "r", "z"):
        weighted_cross.check(name)
    estimates_cross.projection(paper=True)
    estimates_cross.checkshift(paper=True)
    audit(json.loads((top / "even.json").read_text()))
    print("All second checks for lattice.pdf passed.")
