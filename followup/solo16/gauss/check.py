"""Exact proof of the binary Gauss inequalities in README.md. Standard Python."""

import json, sys
from pathlib import Path
from math import comb, factorial
from fractions import Fraction as Q

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from even_check import need, polynomials, positive_ray, evaluate


def taylor(p, x):
    return [evaluate([comb(j, i) * p[j] for j in range(i, len(p))], x) for i in range(len(p))]


def atan(a, n):
    return sum(Q((-1) ** i, (2 * i + 1) * a ** (2 * i + 1)) for i in range(n))


def check(path):
    w = json.loads(Path(path).read_text())
    s, k, a = w["s"], w["k"], w["a"]
    count = w.get("roots", 0)
    need(type(count) is int and count >= 0)
    need(all(type(i) is int for i in [s, k, a] + w["z"] + w["w"]))
    need(
        len(w["z"]) == len(w["w"]) > 0
        and s == 3
        and k in (256, 512, 1024, 2048, 4096)
        and a in (0, 1)
    )
    g, h = polynomials(w["z"])
    f, j = polynomials(w["w"])
    print(path, "scale", s, "K", k, "a", a, "degree", len(f) - 1)
    print("Fourier rays PASS", positive_ray(h), positive_ray(j))
    # exp(-3s), alternating series.
    lo = sum(Q((-3 * s) ** i, factorial(i)) for i in range(100))
    hi = lo + Q((3 * s) ** 100, factorial(100))
    unit = 2**192
    L, U = lo * unit // 1, -((-hi * unit) // 1)
    need(0 < L <= U < unit)
    l = u = unit
    cut = 256
    for m in range(1, cut):
        l = l * L // unit
        u = -((-u * U) // unit)
        if m == 1:
            continue
        x = 2 * m * s
        p = k * evaluate(g, x) - (-1) ** m * evaluate(f, x)
        q = k * evaluate(f, 4 * x)
        need(p * unit + max(l * q, u * q) <= 0, "physical", m)
    tf = taylor(f, 2 * cut * s)
    tg = taylor(g, 2 * cut * s)
    need(
        max(taylor(f, 8 * cut * s)) <= 0 and max(k * x + abs(y) for x, y in zip(tg, tf)) <= 0,
        "tails",
    )
    print("Even shells from 4 through", 2 * cut - 2, "and tails PASS")
    pi = Q(3141592653589, 10**12)
    need(16 * atan(5, 12) - 4 * atan(239, 5) > pi)
    p0 = g[0] + Q(k - 1, k) * f[0]
    q0 = h[0] + Q(a, 65536) * j[0]
    need(p0 > 0 and q0 > 0)
    if count:
        a0 = k * evaluate(g, 2 * s) + evaluate(f, 2 * s)
        b0 = k * evaluate(f, 8 * s)
        c = max(0, Q(a0 * unit + max(L * b0, U * b0), unit * k))
        p0 += count * c / sum(Q(s**j, factorial(j)) for j in range(60))
        print("At most", count, "roots")
    d = q0 / p0 * (2 * pi / s) ** 8
    print("Covolume >", d * 10**9 // 1, "/ 10^9, Gram determinant >", d**2 * 10**6 // 1, "/ 10^6")
    return d


if __name__ == "__main__":
    for fn in sys.argv[1:] or sorted(Path(__file__).parent.glob("r*.json")):
        check(fn)
