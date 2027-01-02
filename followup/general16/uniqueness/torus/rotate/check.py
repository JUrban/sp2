"""Verify the finite evaluations in rotate.tex with integers. Python 3.10+."""

from collections import Counter
from itertools import product
from pathlib import Path
import runpy

lib = runpy.run_path(str(Path(__file__).parent.parent / "audit.py"))
D, P, Q, chi = (lib[x] for x in ("D", "P", "Q", "chi"))
plus, minus, times = (lib[x] for x in ("plus", "minus", "times"))


def geometry():
    """Group all norm-three representatives by (linear part, syndrome)."""
    counts = Counter()
    for linear, const in product(range(1, 16), [0, 1]):

        def mask(i):
            return ((linear & i).bit_count() & 1) ^ const

        half = [i for i in range(16) if mask(i)]
        for other in set(range(16)) - set(half):
            for signs in range(256):
                if signs.bit_count() % 2:
                    syndrome = other
                    for bit, z in enumerate(half):
                        if (signs >> bit) & 1:
                            syndrome ^= z
                    counts[linear * 16 + syndrome] += 2
    assert counts == Counter({v: 512 for v in D})
    print("norm-three vectors", sum(counts.values()), "classes", len(counts))


def kmul(c, z):
    return c * z[0], c * z[1]


def verify(vertices):
    """Use actual cliques, so the polynomials reduce by direct evaluation."""
    n = len(vertices)
    assert len(set(vertices)) == n
    assert all(x == y or Q[x ^ y] for x in vertices for y in vertices)
    # First block, multiplied by 24 before averaging over the 35-space
    z = Counter(x ^ y for x in vertices for y in vertices if x != y)
    a = sum(z[v] * z[w] * (8 * (v == w) - chi(v, w)) for v in z for w in z)
    assert a >= 0
    # Second block, multiplied by 459**2 before averaging over the 120 frequencies
    b = (0, 0)
    r = (-11, 2)
    for k in D:
        u = (0, 0)
        for x in vertices:
            for y in vertices:
                if x != y:
                    u = plus(u, kmul(chi(k, x), (459, 0) if x ^ y == k else r))
        b = plus(b, times(u, u))
    # Multiply the whole score by 8*459**2*D_0
    ell = kmul(7, times(minus((459, 0), r), minus((459, 0), r)))
    r2 = times(r, r)
    d = minus(minus((8 * 459**2 * 56, 0), kmul(8 * 504, r2)), kmul(56, ell))
    g = minus(kmul(-32, ell), kmul(8 * 8064, r2))
    h = kmul(56, plus(plus(kmul(2, ell), (8 * 459**2 * 2, 0)), kmul(8 * 126, r2)))
    pop = kmul(n * (n - 1), minus(kmul(n - 2, plus(kmul(n - 3, d), g)), h))
    score = plus(pop, plus(kmul(8 * a, ell), kmul(56 * 8, b)))
    assert score == (0, 0)
    print("vertices", vertices, "block scores", a, b, "total", score)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    geometry()
    cl = [0, 17, 35, 71, 84, 101, 114]
    for j in range(len(cl) + 1):
        verify(cl[:j])
    verify([0, 17, 35, 17 ^ 35])
