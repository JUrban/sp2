"""Verify the additional scalar inequalities on the adjusted arrays."""

from pathlib import Path
from fractions import Fraction as Q
import json
from test import moments
from cross import cross


def values(name):
    here = Path(__file__).resolve().parent / "adjusted"
    n, V, NV, U = moments(name, here)
    assert 0 < U < 776 * V and 0 < NV < 6999 * V
    assert cross(name, here) == U - 776 * V
    data = json.loads((here / (name + ".json")).read_bytes())
    X, Y = [Q(x, data["base"]) for x in data["X"]]
    beta = Q("41.599")
    assert X * data["base"] == n
    both = (beta * X + Y) / (beta * 4320 + 61440)
    smaller = min(X / 4320, Y / 61440)
    print("counts", X, Y, "balanced", smaller, "weighted", both)
    if name == "newcontact":
        assert X > 6443
    if name == "newweighted":
        assert both > Q("1.348")
    if name == "newsecond":
        assert X > 6243 and Y >= 61440
    if name == "newbalanced":
        assert smaller > Q("1.08458")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for tag in ["newcontact", "newweighted", "newsecond", "newbalanced"]:
        values(tag)
    print("Adjusted scalar tests passed")
