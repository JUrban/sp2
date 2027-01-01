"""Explore linear combinations of moment inequalities on contact triples.

The optimization does not certify anything. Products refer to length-two
contacts. Contributions for distinct products are averaged over permutations.
"""

from itertools import combinations_with_replacement
import os
import numpy as np

bw = np.array([-4, -2, -1, 0, 1, 2], float)
pop = np.array([1, 280, 1024, 1710, 1024, 280], float)
orders = [1, 2, 3, 4, 5, 6, 7, 9]


def P(d, t, n=16, z=1.0):
    v = [np.ones_like(t), t]
    for j in range(1, d):
        v.append(((2 * j + n - 2) * t * v[j] - j * z * v[j - 1]) / (j + n - 2))
    return np.array(v[: d + 1])


def block(a, b=None):
    if b is None:
        b = a
    i, j = np.triu_indices(a.shape[-1])
    return (a[:, i] * b[:, j] + a[:, j] * b[:, i]) / np.where(i == j, 2, 1)


def J(t):
    return t * (t * t - 1) * (t * t - 4)


def F(t, a=0.0838):
    return J(t) * (t + (t * t - 103 / 13) * a)


def chord(t):
    b = ((2 + t / 2) ** 2 / 15 + (1 - t / 2) * (2 - t / 2)) / 2
    ell = 0.013 + (0.9 - t) / 42
    A = 0.75 * t * J(t) * 37.1 * (1 + 0.69 * (t - 0.9)) ** 4
    if mode := os.getenv("PULSE"):
        v, co = map(float, mode.split(","))
        B = co * t ** int(v) * (1 - t)
        h = np.maximum(0.75 * t * J(t) * 10.9, b * A)
        cost = 2 * np.sqrt(np.maximum(B * h * b, 0)) - 6 * B
    else:
        B = A * ell**2
        cost = A * ell * (2 * b - 6 * ell)
    return np.where((t > 0) & (t < 1), cost, 0), np.where((t > 0) & (t < 1), B, 0)


def cap(t):
    return np.where(t <= -3, np.where(t < -3.8, 6.0, 1.0), 0.0)


def basis(t, d, orders):
    pos, lo, neg, sep = orders
    out = []
    if sep and d == 0:
        out.append((t == -4).astype(float))
    for L, mask, x in [
        (lo, (t <= -3) & ((t != -4) | notsep(d, sep)), 2 * t + 7),
        (neg, (t >= -2) & (t <= -1), 2 * t + 3),
        (pos, (t >= 0) & (t <= 1), 2 * t - 1),
    ]:
        out.extend((np.polynomial.chebyshev.chebvander(np.where(mask, x, 0), L) * mask[:, None]).T)
    if d in (4, 5):
        g = basis(np.array([-2.0, -1.0, 0.0, 1.0]), 3, orders)[:, :-1]
        a = np.array(out).T
        a[t == 2] = np.array([-1, 4, -6, 4] if d == 4 else [1, -2, 0, 2]) @ g
        return a
    out.append((t == 2).astype(float))
    return np.array(out).T


def notsep(d, sep):
    return (not sep) or d != 0


def grid(L):
    z = np.array(sorted(set(L)), float)
    v = np.array(list(combinations_with_replacement(range(len(z)), 3)))
    x, y, t = z[v].T / 4
    D = 1 - x * x - y * y - t * t + 2 * x * y * t
    return z, z[v[D >= -1.0e-10]]


def supported(T):
    # We impose coefficient equalities on every integer triple
    # supported by the integer labels, including three absent from BW.
    return np.all(np.isin(T, bw), axis=1)


class Model:
    def __init__(self, B=(5, 3, 3, 1), D=5, cond=None):
        self.B = B
        self.D = D
        self.cond = B if cond is None else cond
        self.sizes = [basis(bw, d, B).shape[1] for d in range(D + 1)]
        self.nc = basis(bw, 0, self.cond).shape[1]
        self.names = {}
        u = 0
        for tag, l in [("p", len(orders)), ("f", 2), ("c", self.nc)] + [
            (d, n * (n + 1) // 2) for d, n in enumerate(self.sizes)
        ]:
            self.names[tag] = slice(u, u + l)
            u += l
        self.closed = bool(int(os.getenv("CLOSED", int(B[-1] == 0))))
        self.n = u + int(self.closed)

    def pairs(self, t):
        out = np.zeros((len(t), self.n + 1))
        out[:, -1] = 1 - chord(t)[0]
        out[:, self.names["p"]] = P(max(orders), t / 4)[orders].T
        for j, a in enumerate((0, 0.0838)):
            out[:, self.names["f"].start + j] = -np.where(t <= -3, F(t, a) / F(-4, a), 0)
        out[:, self.names["c"]] = (6 - cap(t))[:, None] * basis(t, 0, self.cond)
        for d in range(self.D + 1):
            v = basis(t, d, self.B)
            h = block(v) * (1 - t[:, None] ** 2 / 16) ** d
            if not d:
                w = pop @ basis(bw, 0, self.B)
                h -= 2 * block(v, np.broadcast_to(w, v.shape))
            out[:, self.names[d]] = h
        return out

    def triples(self, T):
        out = np.zeros((len(T), self.n + 1))
        V = T.copy()
        for _ in range(3):
            x, y, z = V.T
            out[:, -1] += np.where((x == 2) & (y == 2), chord(z)[1], 0)
            out[:, self.names["c"]] -= 0.5 * (
                cap(x)[:, None] * basis(y, 0, self.cond) + cap(y)[:, None] * basis(x, 0, self.cond)
            )
            M = P(self.D, z / 4 - x * y / 16, 15, (1 - x * x / 16) * (1 - y * y / 16))
            for d in range(self.D + 1):
                out[:, self.names[d]] += (
                    block(basis(x, d, self.B), basis(y, d, self.B)) * M[d, :, None]
                )
            V = V[:, [1, 2, 0]]
        return out / 3

    def multiplier(self, t):
        out = np.zeros((len(t), self.n + 1))
        out[:, self.names["c"]] = -basis(t, 0, self.cond)
        return out

    def entries(self, t, T):
        L = np.r_[self.pairs(t), self.triples(T), self.multiplier(t)]
        EQ = np.r_[np.isin(t, bw[1:]), supported(T), np.zeros(len(t), bool)]
        if self.closed:
            EQ[0] = True
            obj = np.zeros(self.n + 1)
            obj[-2] = 1.0
            h = float(os.getenv("BUFFER", "1"))
            U = np.minimum(1, np.maximum(0.0, 4 + t))
            r = np.where(t <= -3, U / 6, 0.0006 * np.abs(t - np.round(t)))
            w = 1.0e-6 * np.sum(np.where(T <= -3, 4 + T, abs(T - np.round(T))), axis=1)
            L[:, -2] = np.r_[r, h * w, np.full(len(t), h * 1.0e-8)]
            L[EQ, -2] = 0
            # The last triangle row is dependent by a fourth difference in each variable.
            return L[EQ][:-1], L[~EQ], obj
        # Normalization is minus one in the opposite entry.
        skip = t == -4
        obj = L[: len(t)][skip][0]
        L = L[~np.r_[skip, np.zeros(len(L) - len(t), bool)]]
        eq = EQ[~np.r_[skip, np.zeros(len(EQ) - len(t), bool)]]
        return L[eq], L[~eq], obj
