"""Exact local counterexample. Counts at its center only."""

from pathlib import Path
import sys
import numpy as np
from fractions import Fraction as Q
from collections import Counter

sys.path.insert(0, str(Path(__file__).parent.resolve()))
from construction import vectors, outer


def main():
    A = list(vectors())
    B = list(outer())
    assert len(A) == 4320 and len(B) == 4096
    U = np.array(A + B, dtype=np.int64)
    norm = np.sum(U * U, axis=1)
    assert (norm[:4320] == 144).all() and (norm[4320:] == 192).all()
    # Group ordered pairs by the three squared sides, times 36.
    C = Counter()
    for i in range(0, len(U), 128):
        r = slice(i, i + 128)
        d = norm[r, None] + norm[None, :] - 2 * (U[r] @ U.T)
        for k in range(len(d)):
            assert d[k, i + k] == 0
            d[k, i + k] = 1000
        assert d.min() >= 144
        assert (np.sum(d[:, :4320] == 144, axis=1) == np.where(norm[r] == 144, 280, 135)).all()
        a, b = np.nonzero(d < 216)
        for j, k, h in zip(norm[i + a], norm[b], d[a, b]):
            C[int(j), int(k), int(h)] += 1

    def p(d):
        return ((216 - d) * Q(1, 72)) ** 4

    def q(d):
        x = Q(d - 144, 72)
        return (1 - x) * (1 - Q("1.06") * x + Q(".64") * x * x - Q(".36") * x**3)

    H = len(A) + len(B) * p(192)
    T = sum(n * p(j) * q(k) * q(h) for (j, k, h), n in C.items())
    S = sum(n * p(h) * q(j) * q(k) for (j, k, h), n in C.items())
    Z = (2 * T + S) / 3
    assert min(T, S, Z) > H * 298
    cap = 280 * p(192) / (135 * (2 * q(192) + p(192)))
    assert 1 - 2 * cap == Q(15047, 17847)
    strong = 1 - 2 * cap * (1 - q(192) ** 2)
    assert strong == Q(275490007, 325261575)
    assert dict(C) == {
        (144, 144, 144): 4320 * 280,
        (144, 192, 144): 4096 * 135,
        (192, 144, 144): 4096 * 135,
        (192, 192, 192): 4096 * 280,
    }
    for k in sorted(C):
        print(k, C[k])
    print("base mass", H)
    for name, val in zip(("direct", "opposite", "equal"), (T, S, Z)):
        print(name, val / H, float(val / H))
    print("one extra", 1 - 2 * cap, "all extras", strong)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
