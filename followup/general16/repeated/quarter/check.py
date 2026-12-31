"""Pure integer verification of the degree-69 auxiliary function and the parity gap."""

from fractions import Fraction as Q
from math import comb, factorial

# Physical argument z = 2*pi^2*|x|^2/5. Reciprocal argument w = 10*|u|^2.
CONTACT = 15791367  # divide by 10^6
DOUBLES = [
    2369,
    3159,
    3949,
    4741,
    5544,
    6357,
    7216,
    8086,
    9064,
    10011,
    11065,
    12190,
    13328,
    14552,
    15897,
    17375,
    18966,
    20766,
    22756,
    24387,
    28488,
]  # divide by 100
ZEROS = [
    4,
    6,
    8,
    10,
    12,
    14,
    16,
    18,
    20,
    22,
    24,
    26,
    28,
    29,
    31,
    32,
    34,
    35,
    38,
    39,
    42,
    43,
    46,
    47,
    52,
    53,
]  # multiply by 5
N = 69


def mach():
    def atan_bounds(m):
        s = sum(Q((-1) ** j, m ** (2 * j + 1) * (2 * j + 1)) for j in range(12))
        return s, s + Q(1, m**25 * 25)

    a, b = atan_bounds(5)
    c, d = atan_bounds(239)
    lo, hi = 16 * a - 4 * d, 16 * b - 4 * c
    assert 8 * lo**2 / 5 > Q(CONTACT, 10**6) > 15
    return lo, hi


def mul(a, b):
    v = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            v[i + j] += x * y
    return v


def translate(a, c):
    return [sum(a[j] * comb(j, i) * c ** (j - i) for j in range(i, len(a))) for i in range(len(a))]


def values(z, n):
    # v_j(z) = 2^j j! L_j^(7)(z/2)
    v = [1, 16 - z]
    for j in range(1, n):
        v.append((4 * j + 16 - z) * v[j] - 4 * j * (j + 7) * v[j - 1])
    return v


def dot(a, b):
    assert len(a) == len(b)
    return sum(x * y for x, y in zip(a, b))


def null(A):
    # Fraction-free elimination with a free last variable.
    n = len(A)
    assert all(len(row) == n + 1 for row in A)
    old = 1
    B = [row[:] for row in A]
    for k in range(n):
        pivot = B[k][k]
        assert pivot
        for i in range(k + 1, n):
            for j in range(k + 1, n + 1):
                q, r = divmod(B[i][j] * pivot - B[i][k] * B[k][j], old)
                assert r == 0
                B[i][j] = q
        old = pivot
    v = [abs(old)]
    for k in reversed(range(n)):
        q, r = divmod(-dot(B[k][k + 1 :], v), B[k][k])
        assert r == 0
        v.insert(0, q)
    assert all(not dot(row, v) for row in A)
    return v


def verify(lo, hi):
    P = [CONTACT, -(10**6)]
    for a in DOUBLES:
        P = mul(P, mul([-a, 100], [-a, 100]))
    rows = []
    for j in ZEROS:
        v = values(5 * j, N)
        rows.append([dot(P, v[t : t + len(P)]) for t in range(len(ZEROS) + 1)])
    D = null(rows)
    assert len(D) == 27 and min(translate(D, 15)) > 0
    F = mul(P, D)
    assert len(F) == N + 1 and F[0] > 0
    # Direct monomial expansion of the transformed polynomial.
    G = [0] * (N + 1)
    for j, a in enumerate(F):
        for i in range(j + 1):
            G[i] += (
                a * (-1) ** i * comb(j + 7, j - i) * 2 ** (j - i) * (factorial(j) // factorial(i))
            )
    assert min(translate(G, 270)) > 0
    neg = []
    zeros = []
    for t in range(55):
        u = 5 * t
        val = sum(a * u**j for j, a in enumerate(G))
        assert val == dot(F, values(u, N))
        if val < 0:
            neg.append(t)
        if val == 0:
            zeros.append(t)
    assert neg == [5, 9, 13, 17, 21, 25] and zeros == ZEROS
    assert G[0] > 0
    print("degree", N, "double roots", len(DOUBLES), "frequency roots", len(zeros))
    print("residual positive about 15, Fourier tail positive about 270")
    print("negative indices at twice squared frequency", neg)
    R = 16 * Q(F[0], G[0])
    assert 1 + Q(307, 10**8) < R * (lo / 5) ** 8 < R * (hi / 5) ** 8 < 1 + Q(308, 10**8)
    print("relative upper bound between 1.00000307 and 1.00000308")
    return F, G


def time_average_bound(pi_lower):
    # Squared normalized Fourier transform of a ball of radius sqrt(13.5)/2.
    H = Q(27, 2)
    a = pi_lower * Q(3674, 1000)
    assert Q(3674, 1000) ** 2 < H and a > 8
    K = Q(2**8 * factorial(8)) ** 2 * 2 / pi_lower / a**17 / (1 - 64 / a**2)
    # Weighted Zeta(17) using Blichfeldt with the origin removed.
    assert Q(1415, 1000) ** 2 > 2
    zeta = 16 * 2304 * (3 * Q(1415, 1000) - 2)
    assert zeta * K < 10
    print("nonzero Fourier square sum < 10")


def gap():
    target = 2**24
    best = []
    for s in range(9):
        step = 1 << (16 - 2 * s)
        candidates = []
        for n in range(2**s // 11 + 1, 4098):
            m = (target // (n * n * step) + 1) * step
            if s == 8:
                m += (1 - m) % 4
            assert m % step == 0 and m * n * n > target
            candidates.append((m * n * n - target, n, m))
        d, n, m = min(candidates)
        best.append(d)
        print("rank", 2 * s, "min excess", d, "at", n, m)
    assert min(best) == 160
    assert (1 + Q(308, 10**8)) ** 2 * target < target + min(best) < 4097**2
    print("determinant and site count exclude every strict excess")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    lo, hi = mach()
    verify(lo, hi)
    time_average_bound(lo)
    gap()
