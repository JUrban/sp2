"""Cubic frame inequality. Standard library only, including the multiplier check."""

from pathlib import Path
from fractions import Fraction as Q
import json
from itertools import permutations, combinations

if not __debug__:
    raise RuntimeError("Enable assertions")

source = Path(__file__).resolve().parents[2] / "edge" / "barrier"
limit = 776
d = 16


def polynomial():
    # Ten distinct values suffice for degree at most nine.
    coeff = list(
        map(
            Q,
            "1 548/41 3213/41 1702880/5863 30532/41 8272800/5863 80940/41 1070688/533 56430/41 248292/533".split(),
        )
    )
    assert min(coeff) > 0 and sum(coeff) == 8364
    for t in map(Q, range(10)):
        B = [1, t]
        for j in range(1, 9):
            B.append(((2 * j + d - 2) * t * B[-1] - j * B[-2]) / (j + d - 2))
        rhs = Q(12, 697) * (2 * t - 1) * (264 * t**4 + 352 * t**3 + 96 * t * t - 12 * t - 3) ** 2
        assert rhs == sum(x * y for x, y in zip(coeff, B, strict=True))
    lhs = 2 * Q(limit, 8364) - Q(1, d)
    assert lhs > 0 and lhs**2 > Q(1, d**2) * (1 + Q((d - 1) ** 2, coeff[2]))
    print("Gegenbauer polynomial and bound", limit, "PASS")


def moments(name, source=source):
    data = json.loads((source / (name + ".json")).read_bytes())
    # All totals in the numerator units of the input.
    n = data["X"][0]
    p = q = r = v = u = 0
    for a, b, c, m in data["T"]:
        assert 4 <= a <= b <= c
        if a == b == 4:
            p += m
            q += m * (8 - c) ** 2
    edges = list(combinations(range(4), 2))
    seq = [
        [edges.index(tuple(sorted((perm[i], perm[j])))) for i, j in edges]
        for perm in permutations(range(4))
    ]
    for *ds, m in data["Q"]:
        for a, b, c, j, k, l in {tuple(ds[i] for i in t) for t in seq}:
            if a == b == c == 4:
                r += m
                v += m * (8 - j) ** 2
                u += m * (8 - j) * (8 - k) * (8 - l)
    N2 = n + p
    N3 = n + 3 * p + r
    L2 = n + Q(q, 64)
    NL2 = N2 + Q(2 * q + v, 64)
    L3 = n + Q(3 * q, 64) + Q(u, 512)
    V = L2 - Q(N2, d)
    NV = NL2 - Q(N3, d)
    U = L3 - 2 * Q(NL2, d) + Q(N3, d * d)
    return n, V, NV, U


def check(name):
    n, V, NV, U = moments(name)
    assert V > 0 and U > 1000 * V
    # NV cannot exceed 8364 V. The direct bound U <=776 V
    # already fails for each input.
    excess = U - limit * V
    assert excess > 0
    print(
        name,
        "required eigenvalue >",
        (1000 * U // V) / 1000,
        "excess",
        excess,
        "per input unit",
        "excess per counted contact",
        float(excess / n),
    )


if __name__ == "__main__":
    polynomial()
    for name in ("contact", "weighted", "second", "balanced"):
        check(name)
