"""Inspect pair-indexed modes for an antipodal law, numerically."""

from lines import *
from pathlib import Path
import json
from time import perf_counter


def import_file(name):
    if str(name).endswith(".json"):
        Z = json.loads(Path(name).read_text())
        r = Lines(np.array(Z["products"]) / Z["den"])
        J = {tuple(y[:-1]): y[-1] for y in Z["entries"]}
        q = np.array([J.get(tuple(v), 0) for v in r.rep], float)
        assert np.count_nonzero(q) == len(J)
        N = int(Z["N"])
    else:
        z = np.load(name)
        r = Lines(z["t"])
        N = int(z["N"])
        assert np.array_equal(r.rep, z["rep"])
        q = np.maximum(z["q"], 0)
    return r, N, q / q.sum()


def spectrum(r, N, q, D, components=1):
    f = frames(r, N)
    i, j, col, W, X = f
    P, T = r.marginal(q)
    v = np.r_[P, T, q][col] * W / np.sqrt(P[i] * P[j])
    m = r.m
    # zero-product columns survive if the circle weight has residue 0 mod 4.
    for p, b, K in run(X, D):
        if (p + b) % 2:
            continue
        L = filtered(f, r, p, b, K)
        h = K.shape[1]
        A = np.zeros((components, m, m, h, h))
        s = (col >= r.m).astype(int) + (col >= r.m + r.kt).astype(int)
        np.add.at(A, (s % components, i, j), L * v[:, None, None])
        V = A.transpose(0, 1, 3, 2, 4).reshape(components, m * h, m * h)
        V = 0.5 * (V + V.transpose(0, 2, 1))
        yield p, b, V if components > 1 else V[0]


def report(name, D):
    r, N, q = import_file(name)
    p, t = r.marginal(q)
    print("line count", N, "degrees", D, "support", sum(q > 0), p, flush=True)
    t0 = perf_counter()
    A = {}
    for p, b, V in spectrum(r, N, q, D):
        y = np.linalg.eigvalsh(V)
        A[p + b, b] = (y[0], y[-1], sum(y < 0))
    print("seconds", round(perf_counter() - t0, 3), flush=True)
    for k in range(2, D + 1, 2):
        worst, b = min((v, j) for (a, j), v in A.items() if a == k)
        neg = [f"{j}({z})" for (a, j), (x, y, z) in A.items() if a == k and x < -1.0e-6]
        print(k, b, "%.7g" % worst[0], "%.7g" % worst[1], ",".join(neg), flush=True)


if __name__ == "__main__":
    for name in sys.argv[2:]:
        report(name, int(sys.argv[1]))
