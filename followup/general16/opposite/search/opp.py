from nested import *


def P(z, d, D):
    a, b = np.ones_like(z), z
    yield a
    yield b
    for j in range(2, D + 1):
        a, b = b, ((2 * j + d - 4) * z * b - (j - 1) * a) / (j + d - 3)
        yield b


def flow(s, V, N, degree=16, mute=False, sym=True, eps=1.0e-7):
    n = len(s)
    a, b = np.nonzero(np.add.outer(s, s) < 16 + eps)
    if sym:
        ok = a <= b
        a = a[ok]
        b = b[ok]
    q = np.arange(len(a))
    if sym:
        aa = np.r_[a, b[b > a]]
        bb = np.r_[b, a[b > a]]
        qq = np.r_[q, q[b > a]]
    else:
        aa = a
        bb = b
        qq = q
    z = 1 - s[bb] / (8 - s[aa] / 2)
    A = []
    C = []
    B = []
    for j, y in enumerate(P(z, 15, degree)):
        A.append(sparse.coo_matrix((-y, (aa, qq)), shape=(n, len(q))))
        B.append(V)
        C.append(V**2 / N if j == 0 else np.zeros(n))
    A = sparse.hstack([sparse.vstack(A), np.hstack(C)[:, None]])
    prob = linprog(np.r_[np.zeros(len(q)), -1], A, np.hstack(B))
    if not prob.success:
        print(prob.message)
        return
    gamma = prob.x[-1]
    sel = prob.ineqlin.marginals[:n]
    if not mute:
        counts = np.zeros((n, n))
        counts[aa, bb] = prob.x[:-1][qq]
        print("degree", degree, "gamma", round(gamma, 6))
        for i in range(n):
            print(
                "%g count %.3f approx min %.3f load%.3f price%.5g"
                % (s[i], V[i], V[i] / N[i], counts[i].sum() / V[i] + 1, -sel[i]),
                " ".join(
                    "%.2f:%.2f" % (s[j], counts[i, j] / V[i])
                    for j in range(n)
                    if counts[i, j] / V[i] > 1e-3
                ),
            )
    return gamma


s = np.array([4.0, 4.18, 4.71, 6.41, 6.518, 8.5, 8.53333, 9.6, 10, 11.22])
V = np.array([3521, 37, 353, 260, 17435, 10168, 2544, 6168, 4387, 3081]) / 1.0e3
N = (
    np.array(
        [7040, 105, 1011, 14853, 193216, 635500, 169650, 1233700, 1096800, 1540600]
    )
    / 1.0e6
)
if __name__ == "__main__":
    for sym in [True, False]:
        flow(s, V, N, sym=sym)
    w = V.copy()
    for r in [0.98, 0.90, 0.8, 0.7]:
        w[4] = V[4] * r
        print(r, flow(s, w, N, mute=True))
