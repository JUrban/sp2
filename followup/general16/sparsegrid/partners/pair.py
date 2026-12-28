"""An integer matrix test for period type 3a. No numerical optimization."""

import sys
from pathlib import Path
from fractions import Fraction

import numpy as np

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / "periods"))
from check import Cell, check, classify, digits

target = 1148738814500244826


def psd(p, q, r):
    # Subtract target times the all-ones matrix at frequency zero.
    for a in p, q, r:
        a[0] -= target
    # Group equal triples by a short index. Check agreement in all
    # three coordinates before doing each determinant once.
    length = 65521
    seen = np.full(length, -1, dtype=np.int32)
    for start in range(0, len(p), 1 << 20):
        end = min(start + (1 << 20), len(p))
        k = (p[start:end] ^ q[start:end] ^ r[start:end]) % length
        new = seen[k] < 0
        seen[k[new]] = np.arange(start, end, dtype=np.int32)[new]
        idx = seen[k]
        check(np.all(idx >= 0))
        for a in p, q, r:
            check(np.array_equal(a[start:end], a[idx]))
    ix = seen[seen >= 0]
    for j in ix:
        x, y, z = int(p[j]), int(q[j]), int(r[j])
        check(x >= 0 and z >= 0 and x * z >= y * y)
    print("Positive semidefinite", len(p), "matrices,", len(ix), "distinct triples")


def verify():
    reps, _ = classify()
    cell = Cell(reps["3a"])
    t = cell.addr(digits("0200000000000000"), True).item()
    check(0 < t < cell.h)
    short = cell.short()
    base = np.unique(np.r_[0, t, short])
    plus = np.unique(np.r_[base, base ^ t])
    F = []
    for name in ("single", "cross", "paired"):
        f = cell.read(name, True, here)
        v = f.ravel()
        allowed = base if name == "single" else plus
        check(np.count_nonzero(v > 0) == np.count_nonzero(v[allowed] > 0))
        if name == "single":
            scale = int(v[0])
        if name == "paired":
            check(int(v[0]) + int(v[t]) == scale)
        del v
        F.append(cell.transform(f, True).ravel())
        del f
        print("Transformed", name, flush=True)
    check(0 < target < 2**62)
    psd(*F)
    bound = Fraction(cell.n * scale, target)
    print("Scale", scale, "target", target, "upper bound", bound)
    check(526196 < bound < 526197)
    print("PASS at most 526196 occupied sites")


if __name__ == "__main__":
    verify()
