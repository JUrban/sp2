"""Evaluate the long-edge kernel on one rational test triangle outside both tapers."""

from pathlib import Path
import sys
import json

root = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(root / "solo16" / "universal"))
from ucore import Q, Proof, cheb, bilinear


def value(proof, a, b, t):
    r, s = a * a, b * b
    assert -1 <= t <= 1 and 1 < r < proof.T and 1 < s < proof.T
    assert r + s - 2 * a * b * t >= proof.T
    assert r + s - 2 > proof.e and r > Q(2009, 2000)
    x, y = [(v - 1) / (proof.T - 1) for v in (r, s)]
    harmonics = [Q(1), t]
    for j in range(1, 2 * proof.p):
        harmonics.append(((2 * j + 14) * t * harmonics[-1] - j * harmonics[-2]) / (j + 14))
    u, v = [cheb(2 * z - 1, proof.k) for z in (x, y)]
    result = sum(
        bilinear(g, u, v) * harmonics[j] * (a * b if j % 2 else 1) for j, g in enumerate(proof.G)
    )
    for cap in proof.caps:
        f, g = [max(Q(0), 1 - cap.f * z) ** cap.m for z in (x, y)]
        p, q = [cheb(2 * z - 1, cap.ell) for z in (x, y)]
        both = sum((l + h) * c(t) for l, h, c in zip(p, q, cap.cross, strict=True))
        result += (
            f
            * g
            * (cap.rho * cap.diag(t) * (f * (1 - x) ** proof.h + g * (1 - y) ** proof.h) + 2 * both)
        )
    return result


if __name__ == "__main__":
    a, b, t = [Q(x, 10**6) for x in (1006286, 1030981, -521510)]
    z = value(Proof(json.loads(Path(sys.argv[1]).read_text())), a, b, t)
    n = z * 10**13
    print("scaled by 10^13", n.floor(), n.ceil())
    print("FAIL" if z > 0 else "PASS", "at", a, b, t)
