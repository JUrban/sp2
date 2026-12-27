"""Exact Gaussian tests on M and a union of classes in its dual. Standard Python."""

from math import comb, lcm
from fractions import Fraction as Q
import sys, json
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from even_check import need, positive_ray, evaluate


def lag(c, n):
    # clear the product n(n+2)...(n+2d-2) in all polynomials
    a, b = [], []
    h = 1
    for i in reversed(range(len(c))):
        a.append((-2) ** i * h * sum(comb(j, i) * c[j] for j in range(i, len(c))))
        b.append(2**i * h * sum(comb(j, i) * (-1) ** (j - i) * c[j] for j in range(i, len(c))))
        h *= n + 2 * (i - 1)
    return a[::-1], b[::-1]


def series(p, x):
    return [evaluate([comb(j, i) * p[j] for j in range(i, len(p))], x) for i in range(len(p))]


def atan(a, n):
    return sum(Q((-1) ** i, (2 * i + 1) * a ** (2 * i + 1)) for i in range(n))


def exp_bounds(x, bits=208):
    v = Q(1)
    a = 1
    for i in range(1, 100):
        v *= -x / i
        a += v
    b = a - v * x / 100
    return (a * 2**bits // 1, -((-b * 2**bits) // 1))


def check(path):
    w = json.loads(Path(path).read_text())
    n, r, a, ch, split, step0, b, other = [
        w[k] for k in ("n", "r", "a", "chi", "split", "start", "roots", "both")
    ]
    need(all(type(i) is int for i in (n, r, a, ch, split, step0, b, other)))
    need(n in (15, 16) and r in range(n + 1) and (r + n) % 2 == 0 and a in (0, 1, 2))
    need(abs(ch) <= 3 and (ch == 0 or n == 16))
    need(other in (0, 1) and 0 <= b <= 48)
    need(
        (split == 0 and step0 == 0)
        or (split == 2 and step0 in (3, 9) and r == 2 and n == 16)
        or (split == 3 and step0 in (2, 4, 6, 8, -2, -4) and abs(ch) >= 2 and n == 16)
    )
    # With start -2 or -4 we test a ray with spacing 2 in 3*norm, as opposed to spacing 6.
    h = 1 if not split else split ** (r if split == 2 else abs(ch) - 1)
    K = 2 ** ((n + r) // 2)
    L = 3 ** (8 + abs(ch) // 2)
    channels = [(2, [1, -1], K, a)]
    if other:
        channels.append((2, [-1, 1], K, 2 - a))
    if ch:
        base = [0, -1, 1] if abs(ch) == 2 else [-2, 1, 1]
        for j in range(3):
            channels.append(
                (
                    3,
                    [(1 if ch > 0 else -1) * base[(i - j) % 3] for i in range(3)],
                    L,
                    3 if j == 0 else 0,
                )
            )
    z = w["Z"]
    need(len(z) == 1 + bool(split) + len(channels) and len(z[0]) > 1)
    need(all(len(v) == len(z[0]) and all(type(i) is int for i in v) for v in z))
    p, q = zip(*(lag(v, n) for v in z))
    print(path, n, r, a, ch, split, step0, b, other, "degree", len(p[0]) - 1)
    print("Fourier rays PASS", sum(positive_ray(v)[0] for v in q))
    v = int(bool(split))
    origin = Q(q[v][0])
    F = {2: [0] * len(z[0]), 3: [0] * len(z[0])}
    denom = lcm(h, K, L)

    def mul(y, a):
        return [t * a for t in y]

    def plus(y, x):
        return [t + u for t, u in zip(x, y)]

    G = [mul(plus(mul(p[0], h - 1), p[v]), denom // h) for i in range(6)]
    for i, (l, c, k, gain) in enumerate(channels, v + 1):
        m = h if split == l else 1
        origin += Q(m * gain * q[i][0], l**n)
        F[l] = plus(F[l], mul(p[i], denom))
        for j in range(6):
            G[j] = plus(G[j], mul(p[i], -m * c[j % l] * (denom // k)))
    B = 1408
    unit = 2**B
    lo, hi = exp_bounds(Q(1, 2), B)
    cut = 1536
    need(0 < lo < hi < unit)
    low = [unit]
    high = [unit]
    for _ in range(8 * cut):
        low.append(low[-1] * lo >> B)
        high.append(-((-high[-1] * hi) >> B))

    def upper(y, i):
        return y * (low[i] if y < 0 else high[i])

    def bound(X, g, side):
        # e^(X/2) times the physical function, with fixed positive multipliers
        t = evaluate(g, X) * unit
        for ell in (2, 3):
            if side and ell != split:
                continue
            u = ell * ell * X
            t += upper(evaluate(F[ell], u), u - X)
        return t

    for x in range(12, cut, 6):
        need(bound(x, G[x // 6 % 6], False) <= 0, "main", x)
    tails = G[:]
    if split:
        m = mul(plus(p[1], mul(p[0], -1)), denom // h)
        for x in range(abs(step0), cut, 6 if step0 > 0 else 2):
            need(bound(x, m, True) <= 0, "other", x)
        tails.append(m)
    for m in tails:
        need(max(series(m, cut)) <= 0, "long")
    for l in (2, 3):
        need(max(series(F[l], l * l * cut)) <= 0, "dilated", l)
    H = Q(bound(0, G[0], False), unit * denom)
    if b:
        H += b * Q(max(0, bound(6, G[1], False)) * high[6], unit**2 * denom)
    need(origin > 0 and H > 0)
    pi = Q(3141592653589, 10**12)
    need(pi < 16 * atan(5, 12) - 4 * atan(239, 5))
    d = (origin / H) ** 2 * (2 * pi / 3) ** n
    print("Shells and tails PASS, determinant >", d * 10**6 // 1, "/ 10^6", flush=True)
    return d


if __name__ == "__main__":
    for x in sys.argv[1:] or sorted(Path(__file__).parent.glob("*.json")):
        check(x)
