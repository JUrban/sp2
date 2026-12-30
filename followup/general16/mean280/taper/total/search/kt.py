from pk import *
from upper_bounds import refine_9 as r9
import ctypes as ct, os, time
from numpy.ctypeslib import ndpointer
from functools import partial


width = float(os.getenv("H", "0.125"))
cap = 1.0 - 2.0 / (4.0 + width)
budget = float(os.getenv("BUD", "1."))
slope = float(os.getenv("CLIP", "1."))
wide = float(os.getenv("PSI", "0"))


def basis(t, d, k):
    w = np.maximum(t - 0.5, 0.0)
    Z = eb.evaluate(t - slope * w, d, k, True)
    if d >= 2:
        Z[:, d - 1] = 8 * w / width
        Z[:, d] = Z[:, d - 1] ** 2
    return Z


def linearize(x, factors, b, changes, *, n=9, size=N, basis_fn=None):
    """Compute F and differentiate the first seven columns of each active block."""
    m = size - 1
    lost = 8.0 / width * np.maximum(x - 0.5, 0.0)
    correction = 1.0 - wide * (size - 2.0) * lost.mean(axis=1) / 576.0
    nodes = x.ravel()
    pairs = [np.ones_like(nodes), nodes]
    for k in range(1, len(b)):
        pairs.append(((2 * k + n - 2) * nodes * pairs[-1] - k * pairs[-2]) / (k + n - 2))
    pair = np.array(pairs[1:]).T.reshape(len(x), 3, len(b)).mean(axis=1)
    if basis_fn is None:
        basis = chebyshev.chebvander((4 * nodes + 1) / 3, len(factors) - 1)
    kernel = x[:, [2, 0, 1]] - x * x[:, [1, 2, 0]]
    weight = 1 - x * x
    cross = weight * weight[:, [1, 2, 0]]
    q = last = power = np.ones_like(x)
    diagonal = off = 0
    derivatives = []
    for k, block in enumerate(factors):
        basis_k = basis[:, : len(block)] if basis_fn is None else basis_fn(nodes, len(block) - 1, k)
        z = (basis_k @ block).reshape(len(x), 3, -1)
        diagonal = diagonal + power * (1 - lost) * np.sum(z * z, axis=2)
        off = off + q * np.sum(z * z[:, [1, 2, 0]], axis=2)
        if k < len(changes):
            u = z[:, :, :7]
            grad = u * (2 * (power * (1 - lost))[:, :, None] / m)
            w = (1 - 1 / m) * q[:, :, None]
            grad += w * u[:, [1, 2, 0]] + (w * u)[:, [2, 0, 1]]
            jac = basis_k.reshape(len(x), 3, -1).transpose(0, 2, 1) @ grad / 3
            jac = np.einsum("pik,ij->pjk", jac, changes[k], optimize=True)
            derivatives.append(jac.reshape(len(x), -1))
        power = power * weight
        q, last = ((n - 3 + 2 * k) * kernel * q - k * cross * last) / (n - 3 + k), q
    off = off.mean(axis=1)
    scale = diagonal.mean(axis=1) + b.sum() * correction - off
    return off + pair @ b + scale / m, pair + correction[:, None] / m, scale, derivatives


def rules(size):
    rows = []
    for d, starts, ends in [
        (16, [-15, -15, 1, -9, -6, -5, -4, -3, -3, -2], [-1, 8, 8, -5, -3, -3, -2, -2, -2, -1]),
        (64, [-37, -63, 1], [-1, 4, 32]),
    ]:
        if d == 64:
            for e in [16, 64, 256]:
                for j in range(-30, 23):
                    rows.append([64, j, 12, e, common.capacity(e, j, 16, size - 2)])
            for j, (e, c) in zip(
                range(-75, -3), np.array(list(neighbors.adaptive(16))).reshape(-1, 2)
            ):
                rows.append([128, j, 12, e, c])
        for k, (l, h) in enumerate(zip(starts, ends)):
            for j in range(l, h + 1):
                rows.append([d, j, k or 10 + (d == 64), 0, 0])
    a = np.array(rows, float)
    if os.getenv("RANK", "0") == "1":
        a[np.isin(a[:, 2], [10, 11]), 2] = 13
    return a


def costs(x, rows, size):
    # Group the active terms by edge, with k representing the quadratic price family.
    t = x.ravel()
    u = x[:, [1, 2, 0]].ravel()
    v = x[:, [2, 0, 1]].ravel()
    C = np.zeros((len(t), len(rows)))
    h = 1 + t
    s = u + v
    g = u - v
    for k in np.unique(rows[:, 2]).astype(int):
        idx = np.flatnonzero(rows[:, 2] == k)
        rr = rows[idx]
        a = np.maximum(0, 1 - np.abs(t[:, None] * rr[:, 0] - rr[:, 1]))
        if k == 14:
            p, q = rr[:, 3], rr[:, 4]
            L = (p * p + q * q) * 0.5 + p * q * t[:, None]

            def phi(p, q):
                return np.maximum(0.0, np.maximum(0.0, u[:, None] * p + v[:, None] * q) ** 2 - L)

            C[:, idx] = a * (budget * L - (size - 2) * 0.5 * (phi(p, q) + phi(q, p)))
            continue
        if k == 12:
            C[:, idx] = a * (
                rr[:, 4] - (size - 2) * np.maximum(0.0, 1 + (s[:, None] - 1) * rr[:, 3])
            )
            continue
        if k == 0:
            J = h
            Y = np.maximum(0, np.maximum(s, 0.0) ** 2 - h)
        elif k == 1:
            J = h
            Y = np.maximum(0, np.minimum(s, 0.0) ** 2 - h)
        elif k == 2:
            J = 2 * (1 - t)
            Y = np.maximum(0, g * g - 1 + t)
        elif k in (10, 11, 13):
            J = np.minimum(h, -16 * t if k == 10 else (0.0031 if k == 11 else 0) - 15 * t)
            Y = np.maximum(0, np.maximum(s, 0.0) ** 2 - h)
        else:
            J = (k - 2) * np.maximum(0, k - 1 - k * h)
            Y = np.maximum(0, (k - 1) * np.maximum(s, 0.0) ** 2 - k * h)
        C[:, idx] = a * (budget * J - (size - 2) * Y)[:, None]
    return C.reshape(len(x), 3, -1).sum(axis=1)


lib = ct.CDLL("./p.so")
real = ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
i = ct.c_int
d = ct.c_double
lib.tune.argtypes = [d] * 5
lib.tune.restype = None
lib.tune(width, budget, cap, slope, wide)
lib.scan.argtypes = [i, i, d, i, real, real, i, real, real, real, real, i, real]
lib.scan.restype = i
lib.maximize_prices.argtypes = [i, i, d, i, real, real, real, real, i, real, real, i, d]
lib.maximize_prices.restype = None


class Fit:
    def __init__(self, size=N, b=b, F=F, fees=prices):
        self.size = size
        self.rules = rules(size)
        self.b = b
        self.F = F
        self.fees = fees

    def arg(self):
        return (16, len(self.F) - 1, self.size, len(self.rules), self.rules, self.fees)

    def linear(self, t, changes=(), full=False):
        v, pair, scale, D = linearize(
            t, self.F, self.b, changes, n=16, size=self.size, basis_fn=basis
        )
        f = costs(t, self.rules, self.size)
        v += f @ self.fees
        unit = (self.size - 1) ** 2 / np.clip(scale, 0.4, 30.0)
        if not full:
            return v * unit
        return v, unit, pair, f, D

    def grid(self, L=128, extra=(), maximum=2000):
        a = np.arange(-L, L // 2 + 1) / L
        x = np.unique(
            np.r_[
                a,
                extra,
                np.linspace(0.5, cap, 9),
                0.5 + (cap - 0.5) / 25,
                [
                    -1.0,
                    -0.875,
                    -0.75,
                    -0.5,
                    -0.25,
                    -1 / 6,
                    -0.125,
                    -0.0625,
                    0.5 - 1 / 64,
                    0.5 - 1 / 256,
                    0.5,
                ],
            ]
        )
        s = self.b.sum()
        p = np.ones_like(x)
        q = x
        lost = 8.0 / width * np.maximum(x - 0.5, 0.0)
        diag = np.zeros_like(x)
        pair = 0.0
        for j, u in enumerate(self.b, 1):
            pair += u * q
            p, q = q, ((2 * j + 14) * x * q - j * p) / (14 + j)
        Y = np.empty((len(x), len(x), len(self.F)))
        for k, g in enumerate(self.F):
            v = basis(x, len(g) - 1, k) @ g
            Y[:, :, k] = v @ v.T
            diag += (1 - x * x) ** k * np.sum(v * v, axis=1)
        diag = diag * (1.0 - lost) + s * (1.0 - wide * (self.size - 2.0) * lost / 576.0)
        pair += diag / (self.size - 1)
        ans = np.empty((maximum, 4))
        count = lib.scan(*self.arg(), len(x), x, pair, Y, diag, maximum, ans)
        return ans[:count]

    def refine(self, x, it=75, eps=0.0007):
        y = np.empty((len(x), 4))
        lib.maximize_prices(
            *self.arg(),
            self.b,
            np.concatenate([u.ravel() for u in self.F]),
            len(x),
            np.ascontiguousarray(x[:, :3]),
            y,
            it,
            eps,
        )
        return y


if __name__ == "__main__":
    fit = Fit()
    st = time.time()
    z = fit.grid(int(sys.argv[1]) if len(sys.argv) > 1 else 128)
    print("grid", len(z), time.time() - st)
    print(z[:10])
    x = z[:, :3]
    t = fit.linear(x)
    print("discrepancy", np.max(abs(t - z[:, 3])), z[np.argmax(abs(t - z[:, 3]))])
    a = fit.refine(x, 0)
    A = fit.linear(x, full=True)[0]
    print("eval3 discrepancy", max(abs(A - a[:, 3])))
    st = time.time()
    z0 = fit.refine(x)
    print("refined", time.time() - st)
    y = z0[:, :3]
    v = fit.linear(y)
    j = v.argsort()[::-1]
    np.savez("grid", x=x, y=y[j], v=v[j])
    print(np.c_[y[j[:25]], v[j[:25]]])
    print("counts", [(u, int(sum(v > -u))) for u in [1, 5, 20, 50, 100, 200, 500]])
