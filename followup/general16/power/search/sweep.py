from model import *
import ctypes as ct
from numpy.ctypeslib import ndpointer

lib = ct.CDLL("./scan.so")
ar = ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
i = ct.c_int
lib.scan.argtypes = [i] * 5 + [ar] * 8 + [i, ar]
lib.scan.restype = i


def grid(f, h, aa=None, limit=800, res=82):
    n = f.N
    h = np.array(h, float)
    m = len(h)
    r = radius(h)
    w = weight(h)
    tau = h / 4
    cap = T(h[:, None], h)
    if aa is None:
        aa = np.r_[
            np.linspace(-1, 0.50, res),
            np.linspace(0.50, cap.max(), max(3, res // 6)),
            np.arange(-32, 17) / 32.0,
            -1.0 / np.arange(2, 18),
            np.arange(-7, 1) / 64.0,
            0.4921875,
            -0.4999,
            0.4995,
        ]
    t = np.unique(np.r_[aa, cap.ravel()])
    t = t[(t >= -1) & (t <= cap.max() + 1.0e-10)]
    # coefficients of the polynomial in r
    D = np.zeros((len(t), m, m))
    fs = np.zeros((len(t), len(t), len(f.F), 12))
    for k, c in enumerate(f.F):
        z = basis(t, f.deg[k], k)
        L = z @ c[: z.shape[1]]
        R, S, Z = [radial(t) @ q for q in np.split(c[-3 * NR :], 3)] if k <= 14 else (L * 0,) * 3
        p = L @ R.T
        q = S @ L.T
        b = L @ S.T
        d = R @ S.T + L @ Z.T
        e = R @ Z.T
        g = S @ Z.T
        fs[:, :, k] = np.stack(
            (L @ L.T, p + p.T, R @ R.T, q, q.T, d, d.T, S @ S.T, e, e.T, g + g.T, Z @ Z.T), axis=-1
        )
        vec = (
            L[:, None, None, :]
            + R[:, None, None, :] * r[None, :, None, None]
            + S[:, None, None, :] * r[None, None, :, None]
            + Z[:, None, None, :] * (r[:, None] * r)[None, :, :, None]
        )
        D += (1 - t[:, None, None] ** 2) ** k * np.sum(vec * vec, axis=3)
    ps = [np.ones_like(t), t]
    for k in range(1, len(f.b) // len(f.slope)):
        ps.append(((14 + 2 * k) * t * ps[-1] - k * ps[-2]) / (14 + k))
    B = np.stack(ps[1:], axis=-1)
    U, V = pairbase(h, B.shape[-1])
    v0 = U[:, None, :] + V[:, None, :] * f.slope[:, None]
    bb = f.b.reshape(len(f.slope), -1)
    L0 = np.einsum("nd,xsd,ysd,sd->nxy", B, v0, v0, bb, optimize=True)
    D0 = np.sum(v0**2 * bb, axis=(1, 2))
    # endpoint charges
    d, e, a, b = f.rules.T
    v = np.maximum(0.0, 1 - np.abs(d * t[:, None] - e)) * f.fees
    L = (a * a + b * b) * 0.5 + a * b * t[:, None]

    def endpoint(a, b):
        q = np.maximum(a + b * t[:, None], 0.0) ** 2 - L
        return np.stack(
            [np.sum(v * np.maximum(0.0, q - x * L) / (1 - x), axis=1) for x in tau], axis=1
        )

    K = np.sum(v * L, axis=1)[:, None] - endpoint(a, b) - endpoint(b, a)
    # K=half left + half right, pair
    K = (K[:, :, None] + K[:, None, :]) * 0.5
    diag = 0.5 * (D * w + D.transpose(0, 2, 1) * w[:, None])
    dc = D0 * w / (n - w)
    P = L0 + 0.5 * (dc + dc[:, None]) + 3 * K + diag / (n - 1)
    P *= (n - 2) / (n - w - w[:, None])
    P[t[:, None, None] > cap + 1.0e-10] = -1.0e30
    S = diag * ((n - 2) / (n - w - w[:, None])) + f.b.sum()
    out = np.empty((limit, 7))
    q = np.column_stack([f.rules, f.fees])
    inv = 1 / ((1 - tau) * np.maximum(w, FLOOR))
    count = lib.scan(
        int(n),
        len(t),
        m,
        len(f.F),
        len(q),
        t,
        tau,
        inv,
        r,
        fs * ((n - 2) / (n - 1)),
        P,
        S,
        q,
        limit,
        out,
    )
    out = out[:count]
    X = np.column_stack((t[out[:, 1:4].astype(int)], h[out[:, 4:].astype(int)]))
    return X, out[:, 0] * ((n - 1) ** 2)


def compare(f, h, res=82):
    t = time.time()
    X, y = grid(f, h, res=res)
    elapsed = time.time() - t
    raw, sc = f.values(X)
    err = np.abs(raw * (f.N - 1) ** 2 / np.clip(sc, 0.4, 30) - y)
    print(
        "grid",
        len(X),
        "time",
        elapsed,
        "first",
        X[0],
        y[0],
        "last",
        y[-1],
        "max err",
        err.max(),
        "where",
        X[err.argmax()],
        "abs",
        raw[err.argmax()],
        sc[err.argmax()],
    )
    return X, y


if __name__ == "__main__":
    f = start("initial", 17, 16)
    for h in [[0], [0, 0.05], [0, 0.1, 0.3, 0.75, 1.4, H]]:
        X, y = compare(f, h)
        print(np.round(np.column_stack([X[:4], y[:4]]), 5))
