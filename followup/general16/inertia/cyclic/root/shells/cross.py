"""Independent arithmetic for the seven-shell table using Arb and an explicit harmonic series."""

from flint import ctx, arb as R, arb_mat
from pathlib import Path
from itertools import combinations_with_replacement as repeats
from fractions import Fraction as Q

ctx.prec = 420
if not __debug__:
    raise RuntimeError("Run without -O")
D = Path(__file__).parent
a = (D.parents[3] / "uniqueness/cyclic/data.txt").read_text().splitlines()
r = list(map(int, a[1].split()))
m = [Q(int(s), 800000) for s in a[2].split()]
z = [Q(int(x), 10**13) for x in (D / "coefficients.txt").read_text().split()]
I = range(7)
small = {
    tuple(sorted(k)): m[k[0]] * m[k[1]] * q for k, q in zip(repeats(I, 3), z[:84], strict=True)
}
Y = {}
for h, (i, j) in enumerate(repeats(I, 2)):
    vals = []

    def t(k):
        return Q(r[i] ** 2 + r[j] ** 2 - k**2, 2 * r[i] * r[j])

    for k in I:
        vals.append((t(r[k]), small[tuple(sorted((i, j, k)))]))
    for k, w in enumerate(z[84 + 24 * h : 84 + 24 * h + 24]):
        vals.append((((23 - k) * t(80) - Q(4, 5) * k) / 23, w * m[i] * m[j]))
    k = max(range(7, 31), key=lambda l: vals[l][1])
    ang, wt = vals[k]
    wt += m[i] * m[j] - sum(b for a, b in vals) - (m[i] if i == j else 0)
    vals[k] = ang, wt
    assert min(b for a, b in vals) >= 0
    assert all(abs(a) <= Q(4, 5) for a, b in vals)
    if i == j:
        assert wt >= m[i] / 4
    Y[i, j] = [(R(str(a)), R(str(b))) for a, b in vals]
# Average (t+i sqrt(1-t²) u)^j by expanding the even powers of the coordinate u.
# Integrate the polynomials first: the moments of t^k are used with the expanded coefficients.
from math import comb

mom = [Q(1)]
for u in range(1, 81):
    mom.append(mom[-1] * Q(2 * u - 1, 2 * u + 13))


def poly(j):
    co = [R(0) for _ in range(j // 2 + 1)]
    for k in range(j // 2 + 1):
        a = R(str(mom[k] * comb(j, 2 * k)))
        for b in range(k + 1):
            co[b] += (-1) ** b * comb(k, b) * a
    return co


powers = {ij: [sum(v * x**k for x, v in h) for k in range(160)] for ij, h in Y.items()}
margin = R(".006")
for j in range(1, 160):
    c = poly(j)
    A = arb_mat(7, 7)
    for (a, b), v in powers.items():
        w = sum(z * v[j - 2 * h] for h, z in enumerate(c))
        if a == b:
            w += R(str(m[a])) * (1 - margin)
        A[a, b] = A[b, a] = w
    for i in I:
        assert A[i, i] > 0
        for a in range(i + 1, 7):
            for b in range(i + 1, 7):
                A[a, b] -= A[a, i] * A[i, b] / A[i, i]
B = sum(comb(80, k) * Q(9, 25) ** k * Q(16, 25) ** (80 - k) * mom[k] for k in range(81))
assert B * sum(m) < Q(1, 5)
print(
    "Independent check passed at all degrees. Bound on tail norm times 10^6, rounded up:",
    -((-(10**6) * B * sum(m)) // 1),
)
