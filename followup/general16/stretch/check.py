"""Exact contact moments. Needs numpy and python-flint."""

from itertools import product, combinations
from pathlib import Path
import runpy
import numpy as np
from flint import fmpz_poly, fmpz_mat


def nine():
    for i, j in combinations(range(16), 2):
        for p, q in product((-1, 1), repeat=2):
            v = [0] * 16
            v[i], v[j] = 2 * p, 2 * q
            yield 0, v
    for s in range(1, 16):
        for d in (0, 1):
            ids = [j for j in range(16) if (s & j).bit_count() % 2 == d]
            for u in product((-1, 1), repeat=8):
                v = [0] * 16
                for j, a in zip(ids, u):
                    v[j] = a
                yield s + 16 * (u.count(-1) % 2), v


def rows(k, mult):
    if k == 9:
        C = list(range(1, 8)) + [8, 16]
        shell = nine()
        r = 8
    else:
        f = Path(__file__).parent.parent / "reflectcode" / "limit" / "check.py"
        w = runpy.run_path(str(f))
        C = sorted(w["C"])[:k]
        shell = w["shells"]()
        r = 16
    A = {x ^ y for x in C for y in C}
    V = []
    found = set()
    for b, v in shell:
        if b in A:
            found.add(b)
            V.extend([v] * (mult if not b else 1))
    assert found == A
    return np.array(V, dtype=np.int64), r


def sixth(V, r):
    n = len(V)
    # The only pairs needed for the degree-six tensor norm.
    assert n**2 * r**6 < 2**63 and r**6 < 2**31
    X = V.astype(np.int32)
    total = 0
    for i in range(0, n, 128):
        m = X[i : i + 128] @ X.T
        total += int((m**6).sum(dtype=np.int64))
    print("  degree six numerator", total, "scaled mean", 384 * total / (n * n * r**6))
    assert 384 * total == n * n * r**6


def test(k, mult, spectrum):
    V, r = rows(k, mult)
    n = len(V)
    assert 16 * spectrum[-1][0] == n
    assert np.abs(V).max() <= 4 and n <= 17280
    assert np.all((V * V).sum(axis=1) == r)
    assert np.array_equal(16 * (V.T @ V), n * r * np.eye(16, dtype=np.int64))
    i, j = np.triu_indices(16)
    A = V[:, i] * V[:, j]
    B = (A.T @ A) * np.where(i == j, 1, 2)
    target = fmpz_poly([1])
    for v, m in spectrum:
        target *= fmpz_poly([-v * r * r, 1]) ** m
    assert fmpz_mat(B.tolist()).charpoly() == target
    assert spectrum[0][0] * 103 >= 11 * spectrum[-1][0]
    print("k", k, "weight at zero", mult, "rows", n, "spectrum", spectrum, flush=True)
    if k in (7, 8):
        sixth(V, r)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    for args in (
        (5, 2, [(44, 120), (60, 15), (412, 1)]),
        (6, 3, [(66, 96), (74, 36), (90, 3), (618, 1)]),
        (7, 3, [(90, 135), (810, 1)]),
        (8, 4, [(120, 135), (1080, 1)]),
        (9, 2, [(44, 120), (60, 15), (412, 1)]),
    ):
        test(*args)
