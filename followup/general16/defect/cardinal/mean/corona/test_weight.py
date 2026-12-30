"""Bounds for the positive smoothing on the four radial blocks. Needs python-flint."""

from flint import arb, ctx
from math import factorial
from pathlib import Path
import importlib.util
import argparse

spec = importlib.util.spec_from_file_location(
    "kernel", Path(__file__).resolve().parents[1] / "check.py"
)
kernel = importlib.util.module_from_spec(spec)
spec.loader.exec_module(kernel)


def test(strict):
    ctx.prec = 200 if strict else 144
    pi = kernel.pi = arb.pi()
    n = 188 if strict else 160
    J, T = kernel.prob.coefficients(n)[-2:]
    F = kernel.short(T, 44 if strict else 40)
    G = kernel.large(J, T)
    nodes = kernel.rule(52 if strict else 48)
    grid = 6 if strict else 4
    radii2 = [arb(8) / 3, 4 * (arb(27884) / 25000) ** 2, 6 * (arb(51593) / 50000) ** 2, arb(8)]
    counts = [288, 4032, 61440, 522720]
    assert sum(counts) == 588480
    # Uniform tail bound for each integral. The factor 288 is applied after.
    X = 40
    err = arb("3e-12")
    assert (
        16
        * pi**8
        * factorial(7)
        / (pi**2 * radii2[0]) ** 7
        * (arb(10) / 31)
        * (1 + arb(X) / 10) ** (-31)
    ).sqrt() < arb("2.5e-12")
    critical = (arb(1226231035837665) / 10**15) + arb(0, arb("5.01e-15"))
    params = [arb("0.6"), critical, arb("0.8005673"), arb("0.8005674")]
    deriv = [arb(0)] * 25
    ans = [[arb(0)] * 4 for _ in params]
    # The derivative integral on [0,1/8] is estimated directly in absolute value.
    excluded = 288 * 2 * (16 * pi**8 / factorial(7)) / (8**7 * 7)
    assert excluded < arb(".0012")
    panels = [(arb(j) / 16, arb(j + 1) / 16) for j in range(8)]
    panels += [
        (arb(1) / 2 + arb(j) / grid, arb(1) / 2 + arb(j + 1) / grid)
        for j in range(int((X - 0.5) * grid))
    ]
    print("Cusp terms", n, "panels", len(panels), "nodes per panel", len(nodes), flush=True)
    for idx, (left, right) in enumerate(panels):
        for t, w in nodes:
            s = (right + left + (right - left) * t) / 2
            c = 16 * pi**8 * s**7 * w * (right - left) * kernel.h_value(s, F, G) / 2
            term = []
            for r in radii2:
                x = pi * (r * s).sqrt()
                term.append(c * (2 * x).bessel_j(7) / x**7)
            for i, a in enumerate(params):
                q = a / (a + s)
                for k, v in enumerate(term if i < 2 else term[:1]):
                    ans[i][k] += q * v
            if idx >= 2:
                for j in range(25):
                    low = s + arb(j) / 20
                    high = low + arb(1) / 20
                    deriv[j] += term[0] * (s / (high * high)).union(s / (low * low))

    def total(a):
        return sum(t * (v + arb(0, err)) for t, v in zip(counts, a))

    for i, a in enumerate(params):
        value = 288 * (ans[i][0] + arb(0, err))
        print("a", a.str(11), "directions", value.str(11), flush=True)
        if i < 2:
            q = total(ans[i])
            print("Whole patch", q.str(9), flush=True)
        if i == 0:
            assert q > arb("1.002")
        if i == 1:
            assert q > arb("1.203") and value > arb("1.172")
        if i == 2:
            assert value < 1
        if i == 3:
            assert value > 1
    d = min((t * 288 - 288 * err - excluded).lower() for t in deriv)
    print("Derivative lower bound", d.str(10))
    assert d > arb(".1")
    print("PASS")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--strict", action="store_true")
    test(p.parse_args().strict)
