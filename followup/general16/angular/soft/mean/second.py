"""Interpolation check of the mean bound. No polynomial or interval package required."""

from pathlib import Path
from math import comb, lcm, prod
from itertools import permutations
from runpy import run_path
from fractions import Fraction as Q
import numpy as np

tools = run_path(str(Path(__file__).resolve().parents[1] / "whole" / "other.py"))


def read():
    data = list(map(int, Path("data.txt").read_text().split()))
    assert len(data) == 147 and data[0] == 10**9
    L, p = data[1:5], data[5:7]
    assert p[0] > 0 and p[1] > 0
    M = []
    for i in range(7, len(data), 10):
        a, b, c, d, e, f, g, h, j, k = data[i : i + 10]
        m = [[a, b, c, d], [b, e, f, g], [c, f, h, j], [d, g, j, k]]
        z = m if M else [[data[0]] + L] + [[v] + row for v, row in zip(L, m)]
        for n in range(1, len(z) + 1):
            delta = 0
            for pi in permutations(range(n)):
                delta += prod(z[i][j] for i, j in enumerate(pi)) * (-1) ** sum(
                    x > y for i, x in enumerate(pi) for y in pi[i + 1 :]
                )
            assert delta > 0
        M.append(m)
    return L, p, M


def interp(B, D, bits):
    for i in range(B.ndim):
        T, d = tools["transform"](B.shape[0] - 1)
        D *= d
        B = np.tensordot(B, T, axes=([0], [1]))
    C = [-((-v << bits) // D) for v in B.flat]
    assert all(type(v) == int for v in C)
    return np.array(C, dtype=np.int64).reshape(B.shape)


def diagonal(L, p, M, bits, N=8049, lam=8315, cap=576):
    # direct values at 23 equally spaced nodes
    values = []
    n = 22
    for i in range(n + 1):
        x = Q(i, n)
        h = 1 + x / 2
        V = tools["rows"](x, 1)
        a = sum(z * v for z, v in zip(L, V)) / 10**9
        b = ((1 - x) ** 6 * p[0] + (1 - x) ** 9 * p[1]) / 10**9
        F = sum(z * h**k for k, z in enumerate(tools["row"](M, x, x, 1))) / 10**9
        lhs = 2 * lam * a - cap * b - F * (1 - x) / h**5
        den = 1 + (5 * x + 34 * x * x) / 100
        rhs = Q(lam**2, N) * (1 - x / 2) * (1 - x * x / 3) / den
        values.append((rhs - lhs) * den * h**5)
    D = lcm(*(q.denominator for q in values))
    return interp(np.array([int(D * q) for q in values], dtype=object), D, bits)


def grid(M, n, m, near):
    Z = 4 * n * m
    h = lcm(*(comb(k + 13, k) for k in range(14)))
    D = 10**9 * n**6 * h * Z**13
    B = np.empty((n + 1, n + 1, m + 1), dtype=object)
    for i in range(n + 1):
        for j in range(n + 1):
            q = (2 * n + i) * (2 * n + j) * 4 * m * m
            t = [0] * 14
            for k, v in enumerate(tools["row"](M, i, j, n)):
                s = v * Z ** (13 - k) * (h // comb(k + 13, k))
                for r in range(k // 2 + 1):
                    t[k - 2 * r] += s * (-q) ** r * comb(k + 6 - r, 6) * comb(k - r, r)
            for u in range(m + 1):
                z = m * (2 * n + i + j) - (
                    n * u if near else (m - u) * n + u * (6 * n + 2 * i + 2 * j)
                )
                B[i, j, u] = sum(v * (2 * z) ** k for k, v in enumerate(t))
    return B, D


def near(p, M, bits):
    n = 18
    B, D = grid(M, n, n, True)
    H = np.empty_like(B)
    for i, j, k in np.ndindex(B.shape):
        B[i, j, k] *= (n - i) * (n - j) * (2 * n + k) ** 5
        v = (p[0] * n**3 + p[1] * (n - i) ** 3) * (n - i) ** 7
        H[i, j, k] = -v * (2 * n + j) ** 5 * (2 * n + k) ** 5 * (3 * n - 5 * j - 5 * k) ** 2
    return interp(B, D * n**2 * (2 * n) ** 5, bits), interp(
        H, 10**9 * n**10 * (2 * n) ** 10 * (3 * n) ** 2, bits
    )


def ordinates(bits):
    L, p, M = read()
    return diagonal(L, p, M, bits), interp(*grid(M, 16, 13, False), bits), *near(p, M, bits)


def cyclic(B, H):
    plus = B + B.transpose(1, 2, 0) + B.transpose(2, 0, 1)
    # First index of H is the exceptional edge, last two are interchanged.
    assert np.array_equal(H, H.swapaxes(1, 2))
    E = [H.swapaxes(0, i) for i in range(3)]

    def walk(P, T, box, h):
        assert h < 80
        v = P.copy()
        active = [sum(b for j, (a, b) in enumerate(box) if i != j) <= Q(3, 5) for i in range(3)]
        for t, use in zip(T, active):
            if use:
                v += t
        if v.max() <= 0:
            return 1, h
        ranks = []
        for i in range(3):
            c = np.swapaxes(v, i, 0)
            take = (c[2:] > 0) | (c[:-2] > 0) | (c[1:-1] > 0)
            ranks.append(int(np.abs(np.diff(c, n=2, axis=0)[take]).max()))
        for i, t in enumerate(T):
            if not active[i] and sum(a for j, (a, b) in enumerate(box) if i != j) < Q(3, 5):
                j = max((k for k in range(3) if k != i), key=lambda k: box[k][1] - box[k][0])
                ranks[j] += int(abs(t[v > 0]).max()) // 30
        i = ranks.index(max(ranks)) if max(ranks) > 0 else h % 3
        a, b = box[i]
        m = (a + b) / 2
        W = tools["half"](18)
        out = []
        for A, interval in [(W, (a, m)), (W[::-1, ::-1], (m, b))]:

            def split(U):
                S = A @ np.swapaxes(U, i, 0).reshape(19, -1)
                return -((-S.reshape(U.shape).swapaxes(0, i)) >> 18)

            out.append(
                walk(split(P), list(map(split, T)), box[:i] + [interval] + box[i + 1 :], h + 1)
            )
        return sum(a for a, b in out), max(b for a, b in out)

    return walk(plus, E, [(Q(0), Q(1))] * 3, 0)


if __name__ == "__main__":
    assert __debug__
    D, F, B, H = ordinates(25)
    for name, X in zip(["diagonal", "far", "one near term", "one charge"], [D, F, B, H]):
        print(name, X.shape, int(np.abs(X).max()), flush=True)
        assert int(np.abs(X).max()) * 6 * 2 ** (max(X.shape) - 1) < 2**62
    print("diagonal", tools["cover"](D), flush=True)
    print("far", tools["cover"](F), flush=True)
    print("cyclic", cyclic(B, H), flush=True)
