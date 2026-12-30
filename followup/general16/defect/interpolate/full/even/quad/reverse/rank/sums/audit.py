"""Alternate rational audit. Read the type list and witnesses as data, without importing the checker."""

from ast import parse, literal_eval, Assign
from fractions import Fraction as F
from functools import lru_cache
from math import comb
from pathlib import Path
import json

half = F(1, 2)


@lru_cache(maxsize=None)
def powers(d, k):
    """Power coefficients of the normalized harmonics."""
    if k == 0:
        return [F(1)]
    if k == 1:
        return [F(0), F(1)]
    a = [F(0)] + powers(d, k - 1)
    b = powers(d, k - 2) + [F(0), F(0)]
    return [((d + 2 * k - 4) * u - (k - 1) * v) / (d + k - 3) for u, v in zip(a, b, strict=True)]


def bound(p, a, b):
    # Evaluate in the Bernstein basis after x=a+(b-a)u with 0<=u<=1.
    m = len(p) - 1
    assert a <= b
    z = [
        sum(p[j] * a ** (j - i) * comb(j, i) for j in range(i, m + 1))
        * (b - a) ** i
        / F(comb(m, i))
        for i in range(m + 1)
    ]
    return max(sum(comb(h, i) * z[i] for i in range(h + 1)) for h in range(m + 1))


def leaf(d, odd, l, h, left, target, sol):
    # left specifies inclusion of the left endpoint.
    assert type(sol) is list and l <= h
    if isinstance(sol[0], list):
        assert len(sol) == 2 and l < h
        mid = (l + h) / 2
        return leaf(d, odd, l, mid, left, target, sol[0]) + leaf(
            d, odd, mid, h, True, target, sol[1]
        )
    assert len(sol) >= 2 and all(type(x) is int and x >= 0 for x in sol)
    pen = sol[-1]
    m = len(sol) - 1
    p = [F(0)] * (m + 1)
    for j, c in enumerate([10**9] + sol[:-1]):
        for i, v in enumerate(powers(d, j)):
            p[i] += v * c
    excess = 0
    for t in list(range(-3, 3)) + ([half] if odd else []):
        last = min(h, 2 + F(t, 2))
        if last < l or (last == l and not left):
            continue
        L = (t - last) / (4 - last)
        R = (t - l) / (4 - l)
        mid = (L + R) / 2
        ub = max(bound(p, L, mid), bound(p, mid, R))
        if ub > 0:
            assert t == -2 and l >= half and ub <= pen
            M = max(
                i
                for i in range(8)
                if i == 0 or (4 - l >= (5 * l - 2) * i if left else 4 - l > (5 * l - 2) * i)
            )
            excess = pen * M
    assert sum(p) + excess < (target + 1) * 10**9
    return 1


def catalog():
    import ast

    mod = parse(Path("levels.py").read_text())
    cuts = literal_eval(
        next(
            t.value
            for t in ast.walk(mod)
            if isinstance(t, Assign) and getattr(t.targets[0], "id", None) == "cuts"
        )
    )

    def regions(d):
        if d == 0:
            yield F(4), F(4), True
        elif d == 1:
            for j in range(1, 7):
                yield F(j, 2), F(j, 2), True
        elif d >= 14:
            yield F(1, 16), F(3), True
        else:
            x = F(1, 16)
            for end in cuts[d]:
                r = F(end, 100)
                assert r > x
                yield x, r, x == F(1, 16)
                x = r
            assert x == 3

    jobs = set()
    classes = []
    last = []
    for d in range(16):
        for l, r, closed in regions(d):

            def has(x):
                return l < x <= r or (closed and l == x)

            key = (15 - d, True, F(1, 4) / r, min(F(3), F(1, 4) / l), False) if d < 14 else 2
            if d < 14:
                jobs.add(key)
            if d < 2:
                k = d + 1
            elif d == 2 or d == 3:
                exceptional = (
                    {half: 4, F(1): 4, F(3, 2): 4, F(2): 4}
                    if d == 2
                    else {F(2, 5): 7, half: 8, F(1): 8}
                )
                k = 3 if d == 2 else (6 if l < 2 else 4)
                for x, K in exceptional.items():
                    if has(x):
                        assert x == r
                        last.append((d, x, x, K, key))
            elif d == 4:
                k = 13 if has(F(2, 5)) else 12 if l < 1 else 10 if l < F(8, 5) else 9
            elif d < 14:
                k = (d, False, l, r, not closed)
                jobs.add(k)
            else:
                k = 4320
            classes.append((d, l, r, k, key))
    return sorted(jobs), classes + last


def angles(jobs):
    count = 0
    caps = {}
    for job, (k, box) in zip(jobs, json.loads(Path("caps.json").read_text()), strict=True):
        d, odd, l, h, opened = job
        assert 2 <= d <= 15 and F(1, 16) <= l <= h <= 3 and type(k) is int and k > 0
        cuts = {F(i, 2) for i in range(1, 7)}
        if odd:
            cuts.add(F(9, 4))
        for i in range(1, 8):
            cuts.add(F(2 * i + 4, 5 * i + 1))
        spans = sorted(x for x in cuts if l < x < h) + [h]
        if l in cuts and not opened and l < h:
            spans.insert(0, l)
        for r, witness in zip(spans, box, strict=True):
            count += leaf(d, odd, l, r, not opened, k, witness)
            l = r
            opened = True
        caps[job] = k
    print("Angular subintervals", 2 * count)
    return caps


def run():
    jobs, classes = catalog()
    caps = angles(jobs)
    for (w, C), T in zip(
        [(8, 2100), (16, 2500)], json.loads(Path("transfer.json").read_text()), strict=True
    ):
        rows = []
        for (d, l, r, K, B), t in zip(classes, T, strict=True):
            k = caps.get(K, K)
            b = caps.get(B, B)
            rate = (
                100
                if d == 0
                else (70 if d < 4 else 0)
                if w == 8
                else (30 if d < 4 else 16 if d < 7 else 4)
            )
            a = min(F(1), k * l * rate / 1000)
            score = C * (d + 1 - (1 - a) ** 2)
            q = F(t, 100000)
            assert 0 <= k * q <= score
            rows.append((d, r, k, b, a / l, q, (score - k * q) / b))

        def charge(i, j):
            return i[-1] / i[2] + 2 * i[5] / (w * w * min(j[2], i[3]))

        n = 0
        for i in rows:
            for j in rows:
                if i[0] + j[0] >= 16 or i[1] * j[1] < F(1, 4):
                    continue
                cost = (charge(i, j) + charge(j, i) - 2) * w * i[2] * j[2]
                assert cost > C * i[4] * j[4]
                n += 1
        print("Binary rank", 2 * (w.bit_length() - 1), "directed comparisons", n)
    print("PASS")


if __name__ == "__main__":
    assert __debug__
    run()
