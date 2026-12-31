"""Integer proof for seven shells. No third-party packages."""

from fractions import Fraction as Q
from itertools import combinations_with_replacement
from math import comb
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run without -O")

r = [50, 63, 64, 72, 73, 78, 79]
w = [4846075443, 101465919070, 17636148222, 174008571218, 507764649901, 506974892554, 522312000081]
d = 800000  # shell masses w[i]/d
p = 10**13
scale = p * d * d
f = Path(__file__).with_name("coefficients.txt")
z = list(map(int, f.read_text().split()))
assert min(z) >= 0 and len(z) == 756
I = range(7)
pairs = list(combinations_with_replacement(I, 2))
tab = {a: [] for a in pairs}


def angle(i, j, k):
    return Q(r[i] ** 2 + r[j] ** 2 - k * k, 2 * r[i] * r[j])


for q, (i, j, k) in zip(z[:84], combinations_with_replacement(I, 3), strict=True):
    mass = q * w[i] * w[j]
    for a, b, c in set([(i, j, k), (i, k, j), (j, k, i)]):
        tab[a, b].append((mass, angle(a, b, r[c])))
for h, (i, j) in enumerate(pairs):
    M = w[i] * w[j] * p
    head = tab[i, j]
    T = z[84 + 24 * h : 84 + 24 * h + 24]
    t = angle(i, j, 80)
    J = T.index(max(T))
    u = [c * w[i] * w[j] for c in T]
    u[J] += M - sum(c for c, x in head) - sum(u) - (w[i] * d * p if i == j else 0)
    assert min(u) >= 0
    if i == j:
        assert 4 * u[J] >= p * w[i] * d
    head.extend((c, t - (t + Q(4, 5)) * k / 23) for k, c in enumerate(u))
    assert len(head) == 31
    assert sum(c for c, x in head) == M - (p * w[i] * d if i == j else 0)
    assert max(abs(x) for c, x in head) <= Q(4, 5)
print("All 28 zero-variance equalities, angle bounds and thinning reserves passed.")

N = 80


def harmonics(x):
    # H_j = b^j C_j^7(a/b)
    a, b = x.numerator, x.denominator
    last, y = 1, 14 * a
    den = b
    for j in range(1, 2 * N):
        yield y, den * comb(13 + j, 13)
        last, (y, bad) = y, divmod((2 * j + 14) * a * y - (j + 13) * b * b * last, j + 1)
        assert not bad
        den *= b


def sylvester(A):
    pivot = 1
    for i in I:
        u = A[i][i]
        assert u > 0
        for j in range(i + 1, 7):
            for k in range(i + 1, 7):
                A[j][k], b = divmod(u * A[j][k] - A[j][i] * A[i][k], pivot)
                assert not b
        pivot = u


graphs = {ij: [(c, harmonics(x)) for c, x in t] for ij, t in tab.items()}
for j in range(1, 2 * N):
    A = [[0] * 7 for _ in I]
    # Scale the matrix by 1000. Each entry is rounded down at most 31 units.
    # Subtract 7*31 along the diagonal to pay for the rounding and also
    # retain 0.006 times the diagonal of the shell masses.
    for i, k in pairs:
        y = 0
        for c, h in graphs[i, k]:
            a, b = next(h)
            y += (1000 * c * a) // (scale * b)
        if i == k:
            y += 994 * w[i] // d - 217
        A[i][k] = A[k][i] = y
    sylvester(A)
print("159 strictly positive tests, after reserving 0.006 of each diagonal.")

# Uniform remaining angular bound by the exact Laplace integral moment.
q = Q(1)
bound = Q(0)
for k in range(N + 1):
    bound += comb(N, k) * 16 ** (N - k) * 9**k * q
    q *= Q(2 * k + 1, 2 * k + 15)
bound /= 25**N
assert bound * sum(w) / d < Q(1, 5)
print("Higher degrees cost less than 1/5 of the diagonal.")
