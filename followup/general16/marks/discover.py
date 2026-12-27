"""Reproduce the angular coefficients. Floating discovery only."""

from check import table, annulus
import json
import sys

sys.path.insert(0, str(annulus / "wide"))
from find_lines import find

if __name__ == "__main__":
    old = json.loads((annulus / "wide/lines.json").read_text())["rows"]
    new = find(K=5.0, top=650.0, markwt=0.5, lo=11.75)["rows"]
    old[28:38] = new[28:38]
    print(
        "Maximum change in numerator",
        max(abs(i - j) for a, b in zip(table(), old) for i, j in zip(a, b)),
    )
