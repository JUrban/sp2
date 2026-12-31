"""Independent check by fixing a star root and expanding ordered label collisions."""

from fractions import Fraction as Q
from pathlib import Path
from itertools import permutations
import json

if not __debug__:
    raise RuntimeError("Enable assertions")


def gram(q):
    # 512 tr[(xx^t-I/16)(yy^t-I/16)zz^t], given labels xy,xz,yz
    x, y, z = [8 - u for u in q]
    return Q(2 * x * y * z - y * y - z * z + 4, 2)


def star(o):
    # Group by the unordered triple of labels in the contact
    # neighborhood. The fourth vertex is the root.
    triples = {}
    for a, b, c, d, e, f, w in o["Q"]:
        for around, other in [
            ((a, b, c), (d, e, f)),
            ((a, d, e), (b, c, f)),
            ((b, d, f), (a, c, e)),
            ((c, e, f), (a, b, d)),
        ]:
            if set(around) == {4}:
                key = tuple(sorted(other))
                assert key not in triples
                triples[key] = w
                break
    return triples


def cross(name, here=None):
    here = here or Path(__file__).resolve().parents[2] / "edge" / "barrier"
    obj = json.loads((here / (name + ".json")).read_text())
    root = obj["X"][0]
    pair = {c: w for a, b, c, w in obj["T"] if a == b == 4}
    triples = star(obj)
    V = 60 * root + sum(w * ((8 - k) ** 2 - 4) for k, w in pair.items())  # 64 tr(B^2)
    U = gram([0, 0, 0]) * root
    for side, w in pair.items():
        U += w * sum(gram(e) for e in set(permutations((0, side, side))))
    for t, w in triples.items():
        U += w * sum(gram(e) for e in set(permutations(t)))
    E = Q(U - 8 * 776 * V, 512)
    print(name, len(triples), "orbits, exact excess", E)
    assert V > 0
    return E


if __name__ == "__main__":
    for name in ["contact", "weighted", "second", "balanced"]:
        checked = cross(name)
        from test import moments

        _, v, _, u = moments(name)
        assert checked == u - 776 * v
    print("Both computations agree exactly")
