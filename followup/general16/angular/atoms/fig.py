from fractions import Fraction as Q
import json
from pathlib import Path
import sys


def figures(path):
    d = json.loads(Path(path).read_text())
    n = d["size"]
    r = Q(*d["radius"])
    h = r - 4
    z = sum(a[3] for a in d["orbits"])
    first = sum(a[3] * a[:3].count(0) for a in d["orbits"])
    cap = (n - 1) * Q(first, 3 * z)

    def sep(y):
        return 2 * r * (1 - Q(y, d["base"]))

    def q(t):
        s = (t - 4) / 2
        return (
            (1 - s) * (1 - Q(53, 50) * s + Q(16, 25) * s**2 - Q(9, 25) * s**3) if 0 <= s < 1 else 0
        )

    p = n * (1 - h / 2) ** 4
    m = q(r) * sum(
        (n - 1) * Q(z1, 3 * z) * sum(q(sep(d["cos"][i])) for i in [a, b, c])
        for a, b, c, z1 in d["orbits"]
    )
    stars = [n * max(0, 1 - h / b) for b in [Q(1, 8), Q(3, 20), Q(1, 5)]]
    if h:
        assert p > 7253 and m > 528 and all(t < B for t, B in zip(stars, [7040, 7045, 7070]))
    else:
        assert p == 7280 and cap > 533 and m == cap
    print(
        path,
        n,
        r,
        "H",
        round(float(p), 7),
        "caps",
        stars,
        "count",
        round(float(cap), 5),
        "mean",
        round(float(m), 4),
    )
    # Two support slices. The first is obtuse after projecting out the pair.
    # The second violates even a directional allowance with the endpoints removed.
    from itertools import permutations

    def degree(l):
        num = den = 0
        for i, j, k, w in d["orbits"]:
            for a, b, c in permutations([i, j, k]):
                if a == l:
                    den += w
                    if b == c == 0:
                        num += w
        return (n - 2) * Q(num, den)

    t = [Q(z, d["base"]) for z in d["cos"]]
    assert 2 * t[0] > 1 + t[4] and degree(4) > 22
    score = degree(6) * (4 * t[0] ** 2 / (1 + t[6]) - 1)
    assert score > Q(7, 5) and (1 - 15 * h / 4) * score > Q(13, 10)
    print("degree", round(float(degree(4)), 5), "direction", round(float(score), 5))


for a in sys.argv[1:]:
    figures(a)
