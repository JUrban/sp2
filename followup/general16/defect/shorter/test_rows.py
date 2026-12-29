"""Check the cyclic kernels by rational power expansions, Sturm and Bernstein tests."""

from contextlib import redirect_stdout
from functools import cache
from itertools import combinations_with_replacement
from math import comb, isqrt
from pathlib import Path
import io, json
from flint import fmpq as Q, fmpq_poly as P, fmpq_mat as Matrix
from plane import home, table
import estimate as E
from estimate import D, x, basis, sturm
from verify import expansion

unit = 10**14
c = Q(9, 5)
fee = Q(2135, 10**7)
cost = [3200, 4400]
ll = [[56900000, 1000000, 20000, 100], [39000000, 680000, 34000, 100]]
lh = [[5300000, 300, 10], [3200000, 30, 10]]
lines = [0, 1, 3, 8, 16, 29, 49, 78, 120, 179, 262, 378, 540, 765, 1080, 1524, 2160]
faces = range(-2, 2)
low = 2
high = 3
parts = range(-2, 4)


def common():
    # Dimension test for paired lines.
    assert 4**16 < 5**14
    for j in range(2, 17):
        coef = expansion(D.W, 4, j)
        assert coef[0] > 0 and min(coef) >= 0
        assert D.W(4) == 2880 and (D.W(4) / coef[0]).floor() == lines[j]
    assert E.R(-4) == Q(19440, 43) and D.R(-4) == Q(6318, 10)
    assert D.W == x * x * (x * x - 1) * (x * x - 4)
    for d in range(80, 4321):
        assert D.mark(d) + fee * Q(2, 100) * 4320 * d < Q(18, 100) * d
    assert Q(6, 1000) < Q(662, 432000) + Q(79625, 10**7)
    assert Q(530 + 180 - 41098 - 650, 1000) + Q(662, 100) + 4320 * Q(79625, 10**7) < 0
    assert 2 * 81 <= 45 * (2 + c)
    other = Q(375, 360000) * D.W + Q(62, 432000) * E.R - fee * E.F
    return [E.shell() + other, D.reconstruct()[0][0] + other, P([])]


def allowance(V, L):
    p = max(0, Q(3900 - V, 2))
    h = Q(4) ** 16
    for r in range(17):
        if h < Q(5) ** (L + 1 - 2 * (16 - r)):
            return r
        if p <= lines[r]:
            break
        h *= Q(16 - r, 16) * p / (p - lines[r])
    raise ValueError((V, L))


@cache
def controls(n, a, b):
    # Monomial to degree n Bernstein transformation on [a,b].
    return Matrix(
        [
            [
                sum(
                    Q(comb(i, r) * comb(j, r), comb(n, r)) * a ** (j - r) * (b - a) ** r
                    for r in range(min(i, j) + 1)
                )
                for j in range(n + 1)
            ]
            for i in range(n + 1)
        ]
    )


def positive(M):
    assert M == M.transpose()
    r = M.tolist()
    for j in range(1, len(r) + 1):
        assert Matrix([row[:j] for row in r[:j]]).det() > 0


def cheb(z, n):
    t = [P([1])]
    if n:
        t.append(z)
    while len(t) <= n:
        t.append(2 * z * t[-1] - t[-2])
    return t


def polynomials(X, k, b, a):
    # The variable in a discrete block is constant.
    z = x if a >= low else P([a])
    f = [P([])] * (k + 1 + b + 4)
    if a >= low:
        f[: k + 1] = cheb((2 * z - c - X) / (X - c), k)
    if a == low:
        f[k + 1 : k + 1 + b] = cheb((2 * z - c - 2) / (2 - c), b - 1)
    if a in faces:
        f[k + 1 + b + 2 + a] = P([Q(2, 5) if a == -2 else Q(4, 25)])
    return z, f


def cyclic(X, k, b, M, theta, p):
    # K(t,u,v) as a polynomial on each product of parts.
    L = len(M) - 1
    n = k + L
    mats = [Matrix([v[1:] for v in M[0].tolist()[1:]]), *M[1:]]
    polys = [polynomials(X, k, b, a) for a in parts]

    @cache
    def grid(a, r, l):
        z, f = polys[a + 2]
        t = z**r * (4 - z * z / 4) ** l
        f = [t * e for e in f]
        N = n if a >= low else 0
        assert max(g.degree() for g in f) <= N
        return Matrix([[g[i] for i in range(N + 1)] for g in f])

    @cache
    def power(a, b0):
        Z = [Matrix(1 + n * (a >= low), 1 + n * (b0 >= low)) for i in range(L + 1)]
        for j, g in enumerate(basis(1, L, 15)):
            for l in range(1 + j // 2):
                m = j - 2 * l
                for r in range(m + 1):
                    # q(t)^l q(u)^l (-v-tu/4)^m, q(t)=4-t^2/4
                    f = Q((-1) ** m * comb(m, r), 4**r) * Q(2, 5) ** j * g[m]
                    Z[m - r] += f * (grid(a, r, l).transpose() * mats[j] * grid(b0, r, l))
        return Z

    def extra(a, b0, v):
        if min(a, b0) != low:
            return 0
        rows = ll if max(a, b0) == low else lh
        return sum(t * r[min(v + 2, len(r) - 1)] for t, r in zip(theta, rows, strict=True)) / 10**10

    def build(types):
        ans = {}
        for i in range(3):
            a, b0, v = types[i:] + types[:i]
            for j, B in enumerate(power(a, b0)):
                for l, row in enumerate(B.tolist()):
                    for m, z in enumerate(row):
                        if not z:
                            continue
                        if v in faces:
                            z *= v**j
                        key = (l, m, j if v >= low else 0)
                        key = key[-i:] + key[:-i]
                        ans[key] = ans.get(key, 0) + z
            ans[0, 0, 0] = ans.get((0, 0, 0), 0) + extra(a, b0, v)
        return ans

    count = 0
    intervals = {
        low: [(c, Q(2))],
        high: [(2 + (X - 2) * i / p, 2 + (X - 2) * (i + 1) / p) for i in range(p)],
    }
    for tags in combinations_with_replacement(parts, 3):
        F = build(tags)
        a, b0, v = tags
        cnt = sum(t >= low for t in tags)
        if cnt == 0:
            assert F[0, 0, 0] < 0
            count += 1
        elif cnt == 1:
            t = P([F.get((0, 0, i), 0) for i in range(n + 1)])
            assert all(i == j == 0 for i, j, z in F)
            A = 64 - 4 * (a * a + b0 * b0)
            # Round sqrt((ab)^2+4A) up. A feasible height z obeys
            # 4z^2+2abz<=A, hence z<=(-ab+sqrt((ab)^2+4A))/4.
            N = (a * b0) ** 2 + 4 * A
            m = isqrt(N * 10**12)
            r = (Q(m + (m * m < N * 10**12), 10**6) - a * b0) / 4
            assert 4 * r * r + 2 * a * b0 * r >= A
            left, right = (c, Q(2)) if v == low else (Q(2), X)
            right = min(right, r)
            assert left <= right
            if left == right:
                assert t(left) < 0
            else:
                with redirect_stdout(io.StringIO()):
                    sturm(-t, left, right)
            count += 1
        elif cnt == 2:
            T = Matrix(n + 1, n + 1)
            for (i, j, r), z in F.items():
                assert i == 0
                T[j, r] = z
            for x1, x2 in intervals[b0]:
                for y1, y2 in intervals[v]:
                    if (x1 + y1) ** 2 > 32 - 8 * a:
                        continue
                    Z = controls(n, x1, x2) * T * controls(n, y1, y2).transpose()
                    assert max(Z.entries()) < 0, (tags, x1, y1, float(max(Z.entries())))
                    count += (n + 1) ** 2
        else:
            assert X >= 6 - 2 * c
            H = [controls(n, *((c, Q(2)) if a == low else (Q(2), 6 - 2 * c))) for a in tags]
            F1 = [Matrix(n + 1, n + 1) for _ in range(n + 1)]
            for (i, j, r), z in F.items():
                F1[r][i, j] = z
            for i in range(n + 1):
                T = Matrix(n + 1, n + 1)
                for j, u in enumerate(F1):
                    T += H[2][i, j] * u
                Z = H[0] * T * H[1].transpose()
                assert max(Z.entries()) < 0, (tags, float(max(Z.entries())))
                count += (n + 1) ** 2
    return count


def verify(row, raw, check=True):
    z, H0, U, V, L, mode, k, l, b, p, tol = row["parameters"]
    assert row["denominator"] == unit and all(type(a) == int for a in row["parameters"])
    assert 1 <= U <= V <= 4320 and mode in [0, 1, 2] and L >= 0 and 330 <= z <= 400
    assert 4 <= k <= 6 and 4 <= l <= 7 and 1 <= b <= k and 1 <= p <= 16
    X = Q(z, 100)
    H = Q(H0)
    r = allowance(V, L)
    M = []
    assert len(row["matrices"]) == l + 1
    for j, A in enumerate(row["matrices"]):
        n = k + 1 + b + 4 + (j == 0)
        assert len(A) == n and all(len(u) == n and all(type(t) == int for t in u) for u in A)
        B = Matrix(A)
        positive(B)
        M.append(B * Q(1, unit))

    def vector(key, size):
        v = row[key]
        assert len(v) == size and all(type(t) == int and t >= 0 for t in v)
        return [Q(t, unit) for t in v]

    h = vector("h", 3)
    lam = vector("lam", 8)
    theta = vector("theta", 2)
    f = sum(a * z(-x) for a, z in zip(lam[1:], basis(16, 7)[1:], strict=True)) - lam[0]
    f += h[0] * D.R(-x) + h[1] * Q(3, 4) * D.W + h[2] * E.R(-x)
    for a in parts:
        z1, v = polynomials(X, k, b, a)
        F = f(z1) + 2 * sum(M[0][0, i + 1] * u for i, u in enumerate(v))
        for j, m in enumerate(M):
            d = int(j == 0)
            F += ((4 - z1 * z1 / 4) * Q(2, 5)) ** j * sum(
                m[i + d, t + d] * u * w for i, u in enumerate(v) for t, w in enumerate(v)
            )
        if a == low:
            F -= sum(theta)
        if a in faces:
            assert F.degree() <= 0 and F[0] < 0
        else:
            F += raw[mode](-x)
            with redirect_stdout(io.StringIO()):
                sturm(-F, *((c, Q(2)) if a == low else (Q(2), X)))
    offset = M[0][0, 0] + sum(lam[1:]) - h[0] * Q(6318, 10) - h[1] * 2160 - h[2] * Q(19440, 43)
    base = sum(t * u for t, u in zip(theta, cost, strict=True)) * L - 3900 * h[0] * H
    if mode != 2:
        assert sum(h) <= Q(79625, 10**7)
        s, w = [(625, Q(1087, 1000)), (Q(3365, 100), Q(26, 10))][mode]
        base += s
        offset += w + Q(1189 + 180, 1000) + fee * 1710 - 3 - Q(62, 432000) * E.R(-4)
    else:
        assert sum(h) > 0
    gap = min(-offset - (u - 1) * lam[0] - base / u for u in (U, V))
    if mode == 2:
        gap /= sum(h)
    count = cyclic(X, k, b, M, theta, p) if check else 0
    print(
        "Through",
        z,
        "cost",
        H,
        "mode",
        mode,
        "U",
        U,
        V,
        "marks",
        L,
        "rank",
        r,
        "checks",
        count,
        "margin x 10000",
        (gap * 10**4).floor(),
        flush=True,
    )
    return gap, count


def run():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    rows = json.loads((home / "kernels.json").read_text())
    raw = common()
    prices = dict(table)
    prices[200] = 0
    count, idx = 0, 0
    for contact, cuts in [(True, [338, 350, 365, 400]), (False, [330, 338, 356, 365, 400])]:
        previous = 200
        for z in cuts:
            U = 1 if contact else 80
            while U <= 4320:
                row = rows[idx]
                idx += 1
                X, H, m, V, L, i, *_ = row["parameters"]
                assert X == z and 0 <= H <= prices[previous] and m == U and contact == (i == 2)
                margin, n = verify(row, raw)
                assert margin > (150 if contact else Q(6, 100))
                count += n
                U = V + 1
            previous = z
        assert previous == 400
    assert idx == len(rows)
    print("All", idx, "cyclic kernels passed with", count, "off-diagonal tests")


if __name__ == "__main__":
    run()
