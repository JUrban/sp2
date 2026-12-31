"""Cyclic trace test using only integer and rational operations."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from directional import read
from fractions import Fraction as Q
from math import comb
from itertools import combinations_with_replacement

cut = 92
grid = 2**80


def dim(k):
    return comb(k + 15, 15) - (comb(k + 13, 15) if k >= 2 else 0)


def ratios(path, all_ok=True):
    n, c, t, R = read(path)
    D = [sum(h.values()) for h in R]
    S = sum(D)
    m = len(t)
    Z = [[(i, t.index(x), t.index(y), w) for (x, y), w in r.items()] for i, r in enumerate(R)]
    G = [[Q(1)] * m, [Q(x, c) for x in t]]
    for k in range(1, cut):
        G.append([((2 * k + 14) * x * y - k * z) / (k + 14) for x, y, z in zip(G[1], G[-1], G[-2])])
    e2 = max(y * y + (z - x * y) ** 2 / (1 - x * x) for x, y, z in zip(G[1], G[-1], G[-2]))
    eps = Q(2, 10**8)
    assert e2 < eps**2 and Q(n, dim(cut)) < Q(1, 10**11)
    assert 6800 <= n <= 7000
    assert max(map(abs, sum(G, []))) <= 1
    V = [round(Q(n * grid, dim(k))) for k in range(cut)]
    G = [[round(x * grid) for x in v] for v in G[:cut]]
    # Pair traces on the denominator g2
    g2 = S * grid**2
    g3 = grid * g2
    B = [[n * g2 + n * (n - 1) * sum(d * x * y for d, x, y in zip(D, p, q)) for p in G] for q in G]
    L = [r[:] for r in B]
    for i, r in enumerate(L):
        r[i] -= n * V[i] * S * grid
    # More than enough for both error margins
    assert Q(4 * n * n, grid) < Q(1, 10**6)
    assert Q(32 * n**3, grid) < Q(1, 10**6)
    err = (g2 + 10**6 - 1) // 10**6
    if all_ok:
        for i, j in combinations_with_replacement(range(cut), 2):
            if j:
                assert 30 * g2 + err <= L[i][j] <= 14000 * g2 - err

    def cyclic(a, b, d, temp):
        z = n * (n - 1) * (n - 2) * sum(x * y for x, y in zip(temp, G[d]))
        z += grid * (B[a][b] + B[b][d] + B[d][a] - 2 * n * g2)
        for i, j, k in [(a, b, d), (b, d, a), (d, a, b)]:
            if i == j:
                z -= V[i] * B[i][k]
        if a == b == d:
            z += 2 * n * V[a] ** 2 * S * grid
        return z

    def contract(a, b):
        return [sum(G[a][j] * G[b][k] * w for _, j, k, w in zz) for zz in Z]

    print(path, "size", n, "harmonics through", cut - 1)
    if not all_ok:
        a, b, d = 0, 1, 1
        val = abs(cyclic(a, b, d, contract(a, b))) - err * grid
        x = (L[a][b] + err) * (L[a][d] + err) * (L[b][d] + err)
        assert val > 0 and S * val * val > 90**2 * x
        print("violation for 0 1 1 exceeds factor 90")
        return
    total = 0
    best = 0
    for a, b in combinations_with_replacement(range(cut), 2):
        if b == 0:
            continue
        temp = contract(a, b)
        for d in range(b, cut):
            total += 1
            r = abs(cyclic(a, b, d, temp)) + err * grid
            p = (L[a][b] - err) * (L[a][d] - err) * (L[b][d] - err)
            assert 4 * S * r * r < p, (a, b, d)
            best = max(best, (10**6 * S * r * r) // p + 1)
    print(total, "finite triples, squared ratio per million below", best)
    # tail error from replacing K_d by I
    y = Q(1, 10**11)
    assert n - eps * n**2 - y * n > 6700 and n + eps * n**2 < 14000
    assert (14000 + 2 * eps * n**3 + 2 * y * n**2 + 2 * y * y * n) ** 2 < 30 * 6700**2
    print("tail from", cut, "accepted")


if __name__ == "__main__":
    for path in sys.argv[1:]:
        ratios(path, Path(path).name != "fail.json")
