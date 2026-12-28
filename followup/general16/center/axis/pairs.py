"""Pair tests for the labeled-lattice interval criterion."""

import sys
from pathlib import Path
from itertools import combinations_with_replacement
from scalar import Q, bilinear, check, Input

prior = Path(__file__).resolve().parents[3] / "solo16"
sys.path.insert(0, str(prior))
from partner_check import x, y, u, bernstein, split, cells


def kernel(m, i, j, r, s, t, taper=True):
    """(rs)^p times the angular kernel for cosine t/(2 sqrt(rs))."""
    v, w = m.basis(i, r, taper), m.basis(j, s, taper)
    z = [(r * s) ** (m.p - k) * (t / 2) ** (2 * k) for k in range(m.p + 1)]
    return sum(
        bilinear(m.block(l, i, j), v, w) * sum(z[k] * a for k, a in enumerate(f.coeffs()))
        for l, f in enumerate(m.Z)
    )


def charged(w, low, hi, base, tau, depth=0):
    # The uncharged test has already been checked on the larger domain.
    if w.min() >= 0 or (2 - hi[2]) * (base + low[0] + low[1]) >= 1:
        return 1
    if (2 - low[2]) * (base + hi[0] + hi[1]) <= 1:
        return cells(w)
    check(depth < 80, "charge threshold", low, hi)
    j = depth % 3
    a, b = split(w.swapaxes(0, j))
    left, right = hi.copy(), low.copy()
    left[j] = right[j] = (hi[j] + low[j]) / 2
    return charged(a.swapaxes(0, j), low, left, base, tau, depth + 1) + charged(
        b.swapaxes(0, j), right, hi, base, tau, depth + 1
    )


def long_check(m, i, j):
    # Parameter u ranges from zero to one so that a=T+u(r+s-T).
    h = i ^ j
    z = m.r[i] + m.r[j] - m.T[h]
    check(z >= 0)
    r = m.r[i] + m.width[i] * x
    s = m.r[j] + m.width[j] * y
    t = (1 - u) * (r + s - m.T[h])
    cert = bernstein(-kernel(m, i, j, r, s, t, False))
    n = cells(cert)
    check(m.tau <= min(m.width))
    r = m.r[i] + m.tau * x
    s = m.r[j] + m.tau * y
    t = (1 - u) * (r + s - m.T[h])
    K = kernel(m, i, j, r, s, t)
    a = (r + s - m.T[h]) / m.tau
    C = m.pr[h][2] * ((1 - u * a) * (1 - (2 - u) * a)) ** 2
    w = bernstein(-K - C * (r * s) ** m.p)
    count = charged(w, [Q(0)] * 3, [Q(1)] * 3, z / m.tau, m.tau)
    print("Pair", i, j, "bare", n, "charged", count, flush=True)


def pairs(m):
    for i, j in combinations_with_replacement(range(2), 2):
        long_check(m, i, j)


if __name__ == "__main__":
    if len(sys.argv) < 2:
        raise SystemExit("Pass at least one certificate")
    for path in sys.argv[1:]:
        pairs(Input(path))
