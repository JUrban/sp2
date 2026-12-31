from model import *


def spectra(f, X, y):
    t = X[:, :3]
    x = X[:, 3:]
    u, v = rows(t)
    N = f.N
    m = N - 1
    p, q = np.ones_like(t), np.ones_like(t)
    prod = (1 - u * u) * (1 - v * v)
    ww = 1 - t * t
    pow0 = p
    a, b = rows(weight(x))
    gamma = (N - 2) / (N - a - b)
    r, s = rows(radius(x))
    diag = (gamma / (2 * m) * y[:, None] / 3).ravel()
    yy = (1 - 1 / m) * y[:, None] / 3
    for k, A in enumerate(f.trans):
        t0 = t.ravel()
        C = basis(t0, f.deg[k], k)
        if k <= 14:
            Z = radial(t0)
            R0 = Z * r.reshape(-1, 1)
            S0 = Z * s.reshape(-1, 1)
            T0 = Z * (r * s).reshape(-1, 1)
            U = np.column_stack([C, R0, S0, T0]) @ A / N
            V = np.column_stack([C, S0, R0, T0]) @ A / N
        else:
            U = V = C @ A / N
        R = np.roll(U.reshape(len(t), 3, -1), 1, axis=1).reshape(len(t) * 3, -1)
        S = np.roll(V.reshape(len(t), 3, -1), -1, axis=1).reshape(len(t) * 3, -1)
        DD = (U.T * (diag * (pow0 * b).ravel())) @ U + (V.T * (diag * (pow0 * a).ravel())) @ V
        H = DD + (R.T * (q * yy).ravel()) @ S
        H = H + H.T
        value, vec = np.linalg.eigh(H)
        yield k, value, vec, H
        p, q = q, ((13 + 2 * k) * (t - u * v) * q - k * prod * p) / (13 + k)
        pow0 = pow0 * ww


def stats(name):
    d = np.load(name)
    f = read(name, float(d["size"]))
    f.prep()
    keep = d["w"] > 1.0e-10
    yy = d["w"] * d["unit"]
    X = d["x"]
    print("state", name, "n", len(X), "t", round(float(d["t"]), 4), "m", np.sum(keep))
    whole = 0.0
    su = 0.0
    for k, v, V, H0 in spectra(f, X[keep], yy[keep]):
        FF = np.linalg.solve(f.trans[k], f.F[k]) * f.N
        pert = H0 @ FF
        now = np.sum(pert * FF) / 2
        whole += now
        su += np.sum(pert**2)
        print(
            k,
            "spec",
            *(f"{q:.4g}" for q in [*v[:3], *v[-2:]]),
            "cost %.5g" % now,
            "dir %.5g" % np.linalg.norm(pert[:, : f.rank]),
            "miss %.5g" % np.linalg.norm(pert[:, f.rank :]),
        )
    g, _ = f.values(X)
    z = deepcopy(f)
    for F in z.F:
        F *= 0
    print("whole", whole, "check", yy @ (g - z.values(X)[0]), "gradient", np.sqrt(su))


if __name__ == "__main__":
    for name in sys.argv[1:]:
        stats(name)
