"""Determinant eight. Individual labels of price 1/2, then two residual tests."""

from bounds import Q, unit, eta, best, grid, cache, combinations_with_replacement, product

M = Q(113, 10)
assert 2 * M * M < Q(1599, 100) ** 2
half = Q(1, 2)
quarter = Q(1, 4)
eighth = Q(1, 8)


def eta2(k):
    return Q(5, 8) ** (k // 2) * (Q(3, 4) if k % 2 else 1)


def up(x):
    return Q(-(-x * 10**5 // 1), 10**5)


def debit(r, F, top, last):
    gamma = quarter if top else half
    alpha = quarter if top else half if r else 1
    crude = half * (r + 1) + gamma
    if F <= max(1, half * (r + 1)):
        return crude
    return min(
        crude,
        max(
            min(
                half * k + quarter * (r + 1 - k) + gamma,
                half * k + quarter * (r - k) + alpha * 2 ** (r - k) / (F - half * k),
            )
            for k in range(last + 1)
        ),
    )


@cache
def outside(n, m, last):
    T = n * half + 3 * quarter
    E = m * half + 1
    for _ in range(12):
        T = min(T, up(debit(n, M - T, True, last)))
        E = min(E, up(debit(m, M - T - E, False, m)))
    return T + E


def sublist(h, K, S):
    assert h in (1, 2)
    amin = M - S - quarter * h - half
    assert amin > 0
    mx = 0
    for xs in combinations_with_replacement(grid, h):
        charge = sum(eighth / x for x in xs)
        p = 0
        A = min(8, 64 * eta(K))
        a = amin / 2**h
        for i, x in enumerate(xs, 1):
            p += half * x
            a = max(a, (amin - p) / 2 ** (h - i))
            A = min(A, p + 64 * half**i * eta(K - i))
        mx = max(mx, S + A + charge + eighth / a)
    return mx


def inner(h, K, cap=8):
    scaled = 2 * cap * unit
    assert scaled % 1 == 0
    return Q(best(h, K, 128, int(scaled)), 2 * unit)


def run():
    premature = []
    for n, m, h in product(range(8), repeat=3):
        K = max(n + m + h, 3 * n - 1, 2 * m + n - 1)
        S = outside(n, m, n)
        if S + min(8, 64 * eta(K)) + half + quarter * h < M:
            continue
        coarse = S + inner(h, K)
        if coarse < M:
            continue
        premature.append((n, m, h))
        if (n, m) == (3, 3):
            val = sublist(h, K, S)
            print((n, m, h), "inner class", up(val))
        else:
            assert (n, m) in ((3, 4), (4, 4)) and K >= 10
            few = outside(n, m, n - 2) + inner(h, K)
            cap = max(half + 32 * eta(K - 1), 36 * eta2(K - 3))
            assert 64 * eta2(K) <= 36 * eta2(K - 3)
            many = S + inner(h, K, min(8, cap))
            print((n, m, h), "few", up(few), "many", up(many))
            val = max(few, many)
        assert val < M, (n, m, h, val)
    print("ranks", 8**3, "refined", len(premature), "all below", M)


if __name__ == "__main__":
    run()
