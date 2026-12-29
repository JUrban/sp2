"""Rigorous Hankel integrals of powers of the squared frequency times the field spectrum squared.

Use python-flint and assertions. All analytic error estimates are in mean.tex.
"""

import argparse
from pathlib import Path
from flint import arb, arb_poly, arb_mat, ctx

# The sibling file is also called check.py. Use a distinct module for the coefficients.
import importlib.util

spec = importlib.util.spec_from_file_location(
    "probability", Path(__file__).resolve().parents[1] / "prob" / "check.py"
)
prob = importlib.util.module_from_spec(spec)
spec.loader.exec_module(prob)

targets = (8, 10, 12, 14, 16)


def rule(n):
    return [arb.legendre_p_root(n, j, weight=True) for j in range(n)]


def short(T, m):
    # Small side from x=1/8 to pi in panels of ratio at most 9/8.
    poly = arb_poly(T[2:])
    nodes = rule(m)
    parts = []
    a = arb(1) / 8
    while a < pi:
        b = a * 9 / 8
        if b > pi:
            b = pi
        c, h = (a + b) / 2, (b - a) / 2
        assert h * 16 < c
        for t, w in nodes:
            x = c + h * t
            q = (-(pi**2) / x).exp()
            parts.append((-x, w * h * (x / pi) ** 6 * q * q.sqrt() * poly(q)))
        if not b < pi:
            break
        a = b
    return parts


def large(J, T):
    # After removing the two polar terms.
    assert J[0] == 1 and J[1] == -32 and T[0] == T[1] == 0
    return [
        (v, y * (-pi * v).exp())
        for j in range(2, len(J))
        for v, y in [(arb(j - 1), pi * J[j] / 64), (arb(j) - arb(1) / 2, T[j])]
    ]


def h_value(s, F, G):
    u = (-pi * s).exp()
    pole = 32 * s.sinc_pi() + (s - 1).sinc_pi() * pi.exp()
    a = sum(w * (x * s).exp() for x, w in F)
    b = sum(w / (v + s) for v, w in G)
    return u * pole / 32 - 2 / pi**2 * s.sin_pi() * (a + u * b) + arb(0, arb("1e-30"))


def compute(strict):
    global pi
    ctx.prec = 205 if strict else 144
    pi = arb.pi()
    n = 188 if strict else 160
    J, T = prob.coefficients(n)[-2:]
    F, G = short(T, 44 if strict else 40), large(J, T)
    nodes = rule(52 if strict else 48)
    grid = 5 if strict else 4
    s0 = arb(0)
    print("Cusp series", n, "inner nodes", len(F), "outer", len(nodes) * 24 * grid, flush=True)
    if not strict:
        assert len(F) == 1120
    for b, sign in ((122623103583766, 1), (122623103583767, -1)):
        value = h_value(-arb(b) / 10**14, F, G) + arb(0, arb("1e-24"))
        print("H at", -b, "/ 10^14", value.str(9), flush=True)
        assert value * sign > arb("3e-13")
    assert h_value(s0, F, G).contains(1)
    assert h_value(arb(1), F, G).contains(arb(1) / 32)
    M = [[arb(0)] * 5 for n in targets]
    for j in range(24 * grid):
        for t, w in nodes:
            s = (2 * j + 1 + t) / (2 * grid)
            v = w / (2 * grid) * 16 * pi**8 * s**7 / 5040 * h_value(s, F, G) ** 2
            for index, n in enumerate(targets):
                z = pi * (s * n).sqrt()
                r = v * 5040 * (2 * z).bessel_j(7) / z**7
                for k in range(5):
                    M[index][k] += r
                    r *= s

    # Uniform errors for the outer rule and the final ray.
    for i, r in enumerate(M):
        for j, y in enumerate(r):
            r[j] = y + arb(0, arb("1e-19"))
        print(targets[i], *(x.str(10) for x in r), flush=True)
    return M


def separate(M):
    assert -arb("5.503e-9") < M[1][0] < -arb("5.502e-9")
    scale = [10**7, 10**8, 10**9, 10**10, 10**11]
    A = arb_mat([[x * t for x, t in zip(col, scale)] for col in zip(*M)])
    y = A.solve(arb_mat([[-1], [0], [0], [0], [0]]))
    print("Positive linear combination giving (-1,0,0,0,0)")
    for i, t in enumerate(scale):
        c = t * y[i, 0]
        print(targets[i], c.str(9))
        assert c > 0
    assert sum(t * y[i, 0] for i, t in enumerate(scale)) < 530 * 10**9
    print("PASS")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--strict", action="store_true")
    args = p.parse_args()
    separate(compute(args.strict))
