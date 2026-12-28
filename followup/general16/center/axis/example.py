"""Lift an old one-label certificate for testing the two-label verifier.

This example is intentionally weaker than the Barnes-Wall density.
It is for testing the sign routines and cannot prove optimality.
"""

from pathlib import Path
import sys
import json


def lift(o):
    k = len(o["G"][1])
    blocks = []
    for j, M in enumerate(o["G"]):
        s = int(j == 0)
        ix = list(range(s)) + 2 * list(range(s, s + k))
        blocks.append([[M[a][b] + int(i == l) for i, a in enumerate(ix)] for l, b in enumerate(ix)])
    price = o["b"][:3] + o["b"][4:]
    return dict(
        low="1/1000000000",
        high="1/1000000000",
        tau=o["tau"],
        scale=o["scale"],
        radial=[o["z"]] * 2,
        axial=[[0] * (len(o["z"]) - 1)] * 2,
        prices=[price] * 2,
        grams=blocks,
    )


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[3] / "solo16" / "cyclic" / "witness.json"
    d = lift(json.loads(path.read_text()))
    Path(sys.argv[1]).write_text(json.dumps(d, separators=(",", ":")) + "\n")
