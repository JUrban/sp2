"""Partner envelopes by convexity, then enumeration with integer bounds."""

import sys, json
from pathlib import Path
from math import prod, isqrt

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / "weighted"))
from weights import D, Q, x, R, F, L
from heights import table, cut
from verify import basis, sturm


def shell():
    (f, g, h), (u, v, t) = D.reconstruct(json.loads((here / "combined.json").read_text()))
    a, b = divmod(-g, -x * (x + 1) ** 2 * (x + 2) ** 2 * (x + 3) ** 2)
    assert not b and Q(4899, 1000) ** 2 > 24
    sturm(a, -Q(4899, 1000), 0)
    a, b = divmod(-h, (1 - x) * (x + 6) * prod((x + i) ** 2 for i in range(5)))
    assert not b
    sturm(a, -6, 1)
    v1 = 4320 * u + 61440 * v
    v2 = 4320 * v + 61440 * t
    assert 2 * v2 - h(6) == 1
    assert 2 * v1 - f(4) - f(-4) < -Q(65, 100)
    assert 4320 * (f(4) + f(-4) - v1) + 61440 * (h(6) - v2) < 625
    assert -f(-4) < Q(1087, 1000)
    return f


def add(row):
    z = [Q(a, 10**10) for a in row]
    assert len(row) == 8 and min(z) >= 0
    p = sum(b * t for b, t in zip(basis(16, 7)[1:], z[1:])) - z[0]
    assert max(p(i) for i in (-1, 0, 1, 2)) < 0
    return p(-x), z[0], sum(z[1:])


def functions():
    assert cut == Q(193, 100)
    p, u, v = add(
        [
            140810100,
            3004674900,
            0,
            33713449200,
            62459648600,
            74310007000,
            191897303300,
            164443559800,
        ]
    )
    sturm(-p - Q(53, 10) * (2 - x), cut, 2)
    sturm(-p, 2, 4)
    assert u * 4319 + v < 115 and Q(334, 100) * u < 1 and 299 + Q(334, 100) * 115 < 700
    assert Q(53, 10) * (2 - cut) == Q(371, 1000)
    assert Q(371, 1000) * (2 * 234 + 2) < 45 * (2 + cut)
    B = [382070000, 7228974220, 0, 75734681910, 169576357370, 135266266290, 520996297950, 0]
    C = [100, 22592490, 99817727, 180739918, 1613103766, 0, 3980385917, 0]
    E = [100, 27614834, 122007359, 220918676, 1971699179, 0, 4865231741, 0]
    other = Q(375, 360000) * D.W + Q(62, 432000) * R - L * F
    f = shell()
    (g, _, _), _ = D.reconstruct()
    z = []
    for aux, a in [(B, D.R), (C, f + other), (E, g + other)]:
        h, u, v = add(aux)
        p = a(-x) + h
        assert Q(282842713, 10**8) ** 2 > 8 and Q(2828, 1000) ** 2 < 8
        sturm(-p, cut, Q(282842713, 10**8))
        sturm(p.derivative(), Q(2828, 1000), Q(366, 100))
        sturm(x * p.derivative().derivative() - p.derivative(), Q(2828, 1000), Q(366, 100))
        print("Convex in the squared parameter", u, v)
        z.append((p, u, v))
    return z


def tail(p, X):
    v = X**2 - 8
    k = int((8 / v).floor())
    r = 8 + (8 - k * v)
    den = 10**9
    t = Q(1 + isqrt(int((r * den**2).floor())), den)
    assert t * t >= r and t <= Q(366, 100)
    return k * max(0, p(X)) + max(0, p(t))


def verify():
    (p, b, v), *prices = functions()
    unit = 10**10
    a = 540 * Q(117, 100) - v
    assert a - b * 4319 - tail(p, Q(366, 100)) > 0 and b < 1
    assert (366, 70000) in table and (354, 30300) in table
    assert R(-4) == Q(19440, 43)
    marks = [D.mark(i) for i in range(4321)]
    assert min(y - x for x, y in zip(marks, marks[1:])) > -Q(9, 100)
    best = Q(0)
    prev = 0
    cnt = 0
    for X, H in table:
        if X > 354:
            break
        x0 = Q(X, 100)
        rate = int(((a - tail(p, x0)) * unit).floor())
        mult = int(b * unit)
        assert Q(mult, unit) == b
        upper = [
            (u * (rate - mult * (u - 1)) + unit // 100 - 1) // (unit // 100) for u in range(4321)
        ]
        rows = []
        for (f, c, h), s, q, w in zip(
            prices, [625, Q(3365, 100)], [-Q(65, 100), -Q(90, 100)], [Q(1087, 1000), Q(2600, 1000)]
        ):
            value = w + h + tail(f, x0)
            assert c >= 0 and value + Q(1189, 1000) - 3 - Q(62, 432000) * R(-4) + L * (
                Q(35, 100) * 4020 + 198 - Q(2, 100) * 8640
            ) > Q(9, 100)
            rows.append((s, q, c, value))
        cases = 0
        for t in range(1, 300):
            n = 4320 - t
            # Find the largest allowed U directly.
            rhs = n * (t * 100 - prev)
            if rhs <= 0:
                assert a - tail(p, x0) - b * 4319 > 0
                continue
            u = n
            while u >= 235 and upper[u] > rhs:
                u -= 1
            if u < 235:
                continue
            assert t > 1
            cases += 1
            d = t + u
            cost = min(s + q * t + (w + c * (u - 1)) * u for s, q, c, w in rows)
            perp = (Q(35, 100) * n + 198) * u + Q(2, 100) * (n - u) * d
            cost += Q(6, 1000) * t * t + Q(53, 100) * t + marks[d] + L * perp + Q(1189, 1000) * u
            cost += (Q(662, 100) * n * t - (6 * 2160 + Q(62, 100) * R(-4)) * u) / 4320
            value = Q(int((cost * 10**7).ceil()), t * 10**7)
            assert value < Q(368, 9) + Q(21, 100), (X, t, u, float(value))
            if value > best:
                best = value
                loc = X, t, u
        print("Through", X, "previous cost", prev, "loss in inverse units", rate, "cases", cases)
        cnt += cases
        prev = H
    print(cnt, "retained endpoints, maximum", best, "at", loc)


if __name__ == "__main__":
    verify()
