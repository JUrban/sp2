"""Enforce exact values/gradients at the prescribed zeros of the certificate."""

from kd_sharp import *

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from check import Test, Q
from flint import fmpq_mat, fmpz_mat
import math, json
import scipy.linalg as la


def residual(T, w):
    # Build rational polys even with indefinite input.
    u = Test.__new__(Test)
    u.n = T.n
    u.r = T.r
    M = []
    k = 0
    for m in T.dims:
        A = [[0] * m for j in range(m)]
        for i in range(m):
            for j in range(i, m):
                A[i][j] = A[j][i] = w[k]
                k += 1
        M.append(A)
    u.M = M
    u.b = w[k:]
    return dict(n=u.n, r=u.r, M=M, b=w[k:])


def constraints(T, w):
    # Extract the linear equations column by column, without any definiteness assumption.
    raw = residual(T, w)
    block = Test.__new__(Test)
    block.M = raw["M"]
    block.b = raw["b"]
    block.r = raw["r"]
    block.n = raw["n"]
    block.prepare()
    g, a, b, h = block.polys()
    base = grid(2, 0.5)
    L = [(g, a, b, h)[int(i)](*[Q(int(t * 2), 2) for t in (x, y, z)]) for i, x, y, z in base]
    for j, k in [(1, 3), (2, 1), (2, 2), (3, 1), (4, 1), (6, 2)]:
        i, x, y, z = base[j]
        L.append((g, a, b, h)[int(i)].derivative(k - 1)(*[Q(int(t * 2), 2) for t in (x, y, z)]))
    return L[1:]


def coords(T):
    w = []
    u = 0
    for m in T.dims:
        for i in range(m):
            for j in range(i, m):
                w.append([u + i * m + j, u + j * m + i])
        u += m * m
    w.extend([[u + j] * 2 for j in range(T.h)])
    return np.array(w)


def solve(file, bits=40, lll=False):
    data = np.load(file)
    T = Kernel(int(data["r"]), 2160)
    ix = coords(T)
    n = len(ix)
    R = rows(T)
    D = (R / T.norm)[..., ix].mean(axis=-1)
    used = la.qr(D, pivoting=True)[2][: len(R)]
    target = (data["z"] * T.norm)[ix].mean(axis=-1)
    units = np.eye(n, dtype=int).tolist()
    goal = np.rint(target * 2.0**bits).astype(np.int64).tolist()
    if not lll:
        M = fmpq_mat([constraints(T, units[i]) for i in used]).transpose()
        b = fmpq_mat([constraints(T, goal)]).transpose()
        x = M.solve(b)
        for i, q in zip(used, x.entries()):
            goal[i] = goal[i] - q
        _, b = fmpq_mat([goal]).numer_denom()
        out = list(map(int, (fmpq_mat([goal]) * b).entries()))
    else:
        M = fmpq_mat([constraints(T, v) for v in units]).transpose()
        print("Rank", M.rank(), n, flush=True)
        M = M.numer_denom()[0]
        print("finding integral basis", flush=True)
        H, X = M.transpose().hnf(transform=True)
        B = fmpz_mat([u for u in X.tolist() if any(u)][M.nrows() :])
        assert (M * B.transpose()).is_zero()
        print("Reducing", B.nrows(), flush=True)
        B = B.lll()
        V = np.array(B.tolist(), dtype=float)
        print("Reduced basis", np.max(abs(V)), flush=True)
        fit = np.linalg.lstsq(V.T, target * 2.0**bits, rcond=None)[0]
        out = list(map(int, (fmpz_mat([np.rint(fit).astype(np.int64).tolist()]) * B).entries()))
    g = math.gcd(*out)
    out = [v // g for v in out]
    assert not any(constraints(T, out))
    print(
        "digits",
        len(str(max(out))),
        "error",
        np.max(abs(np.array(out, dtype=float) * target.max() / max(out) - target)),
    )
    return residual(T, out)


if __name__ == "__main__":
    a = solve(sys.argv[1], int(sys.argv[3]), len(sys.argv) > 4)
    Path(sys.argv[2]).write_text(json.dumps(a) + "\n")
