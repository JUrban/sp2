"""Independent construction by a leading coefficient fixed in a 69 by 69 solve. Requires python-flint."""

from flint import fmpz_poly as P, fmpz_mat, fmpz, fmpq as Q
import math

X = P([0, 1])


def rows(x, d):
    v = [x**j * d ** (69 - j) for j in range(70)]
    return v, [i * w for i, w in enumerate(v)]  # x f'(x) at x/d, common scaling


def solve():
    # Build the transform of each monomial by differentiating in the
    # Gaussian scale. No Laguerre or three-term recurrences are needed.
    W = [P([1])]
    for k in range(69):
        W.append((16 + 2 * k - X) * W[-1] + 2 * X * W[-1].derivative())
    M = [rows(15791367, 10**6)[0]]
    roots = [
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
    ]
    for x in roots:
        M.extend(rows(x, 100))
    active = list(range(4, 29, 2)) + [29, 31, 32, 34, 35, 38, 39, 42, 43, 46, 47, 52, 53]
    for k in active:
        M.append([g(5 * k) for g in W])
    assert len(M) == 69
    # The leading coefficient of F is -1 before clearing denominators.
    A = fmpz_mat([r[:69] for r in M])
    sol = A.solve(fmpz_mat([[r[69]] for r in M]))
    den = fmpz(1)
    for i in range(69):
        den = den.lcm(sol[i, 0].q)
    F = P([(den * sol[i, 0]).p for i in range(69)] + [-den])
    G = sum(c * u for c, u in zip(F.coeffs(), W))
    assert F[0] > 0 and G[0] > 0 and F.degree() == G.degree() == 69
    factor = P([15791367, -(10**6)])
    for x in roots:
        factor *= (100 * X - x) ** 2
    # F is primitive up to sign. Clear redundant factors in each physical root.
    factor = factor // factor.content()
    residual, rem = divmod(F, factor)
    assert rem.is_zero() and residual.degree() == 26
    assert min(residual(X + 15).coeffs()) > 0
    assert min(G(X + 270).coeffs()) > 0
    assert [i for i in range(54) if not G(5 * i)] == active
    assert [i for i in range(54) if G(5 * i) < 0] == [5, 9, 13, 17, 21, 25]

    # Rational pi bracket. An independent arctan identity:
    # pi/4 = atan(1/2)+atan(1/3).
    def bounds(m):
        a = sum(Q((-1) ** i, m ** (2 * i + 1) * (2 * i + 1)) for i in range(28))
        return a, a + Q(1, m**57 * 57)

    a, b = bounds(2)
    c, d = bounds(3)
    assert 8 * (4 * (a + c)) ** 2 / 5 > Q(15791367, 10**6)
    excess = 16 * Q(F[0], G[0]) * (4 * (b + d) / 5) ** 8 - 1
    assert Q(30758, 10**10) < excess < Q(30759, 10**10)
    print("full linear system and signs OK; excess between 3.0758 and 3.0759 ppm")
    # Independent exclusion by factoring q+d into n*n*m for small d.
    q = 2**24
    assert (1 + excess) ** 2 * q < q + 104
    for d in range(1, 104):
        for n in range(1, math.isqrt(q + d) + 1):
            if (q + d) % n**2:
                continue
            m = (q + d) // n**2
            if m % 4 not in (0, 1):
                continue
            v2 = (m & -m).bit_length() - 1
            rmin = max(0, (17 - v2) // 2)
            assert n * 11 <= 1 << rmin
    print("no possible site count at excess integer 1 through 103")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    solve()
