from ball import *
from scipy.optimize import linprog
from scipy import sparse
from itertools import combinations_with_replacement as cwr
from math import comb


def pair_radii(D, A, B):
    def cap(a, b):
        return (
            V
            * a**16
            * betainc(
                8.5, 0.5, np.maximum(0, 1 - (D + a * a - b * b) ** 2 / (4 * D * a * a))
            )
            / 2
        )

    return cap(A, B) + cap(B, A)


def triple_radii(G, R):
    # G opposite edges of radii R
    z = np.zeros(G.shape[1])
    for i in range(3):
        a, b, c = np.roll(G, i, axis=0)
        x, y, w = np.roll(R, i)
        t = np.sqrt(b * c)
        cos = (c + b - a) / (2 * t)
        sin = np.sqrt(np.clip(1 - cos * cos, 1.0e-14, 1))
        u = (c + x * x - y * y) / (2 * x * np.sqrt(c))
        v = (b + x * x - w * w) / (2 * x * np.sqrt(b))
        for mu, nu in [(u, v), (v, u)]:
            hi = np.arccos(np.minimum(mu, 1))
            lo = np.clip(np.arctan2(nu - mu * cos, mu * sin), -hi, hi)
            half = (hi - lo) * 0.5
            m = lo[:, None] + (theta[None, :] + 1) * half[:, None]
            z += (
                x**16
                * half
                * (np.maximum(0, 1 - (mu[:, None] / np.cos(m)) ** 2) ** 8 @ gauss)
            )
    return z * (V / (2 * np.pi))


def weights(radius, deg=3, threshold=1e-10, path=None):
    if path is None:
        path = p / "tapered" / "fit.npz"
    D, M, G, H = model(path)
    R = max(radius)
    use = triple(G, R) * H > threshold
    G = G[:, use]
    H = H[use]
    ok = pair(D, R) * M > threshold
    D = D[ok]
    M = M[ok]
    print("sizes", len(D), len(H), flush=True)
    # count ordered subsets by bin labels. Mixed constant moments are totals over assignments
    out = []
    n = len(radius)
    for k in range(1, deg + 1):
        m = np.empty((n,) * k)
        if k == 1:
            m[:] = V * radius**16
        if k == 2:
            for i, j in cwr(range(n), 2):
                m[i, j] = m[j, i] = M @ pair_radii(D, radius[i], radius[j])
        if k == 3:
            gg = np.concatenate(
                [G[list(row)] for row in itertools.permutations(range(3))], axis=1
            )
            hh = np.tile(H, 6)
            for row in cwr(range(n), 3):
                x = triple_radii(gg, radius[list(row)]) @ hh
                for a in itertools.permutations(row):
                    m[a] = x
        for i in range(k):
            m = np.diff(m, axis=i, prepend=0.0)
        out.append(m)
    return out


def patterns(R):
    w = 1 - R**2 / 2

    def rec(row, a, b):
        if len(row) >= 17:
            return
        for i in range(row[-1] if row else 0, len(R)):
            y, z = a + w[i], b + w[i] ** 2
            if (2 - y) ** 2 + 1e-10 < (len(row) + 1) * z or y > 2:
                continue
            u = row + (i,)
            yield u
            yield from rec(u, y, z)

    return list(rec((), 0.0, 0.0))


def feats(R, rows, out):
    n = len(R)
    groups = []
    for k, M in enumerate(out, 1):
        for r in cwr(range(n), k):
            scale = math.prod(math.factorial(r.count(i)) for i in set(r))
            groups.append((r, M[r] / scale))
    groups = dict(groups)
    idx = {r: j for j, r in enumerate(groups)}
    X = []
    Y = []
    for j, u in enumerate(rows):
        for k in range(1, len(out) + 1):
            t = [idx[w] for w in itertools.combinations(u, k)]
            X.extend(t)
            Y.extend([j] * len(t))
    A = sparse.csr_matrix((np.ones(len(X)), (X, Y)), shape=(len(idx), len(rows)))
    return A, np.array(list(groups.values())), list(groups)


def test(R, out=None, deg=3, gap=0):
    print("grid", R)
    rows = patterns(R)
    print("patterns", len(rows), flush=True)
    if len(rows) > 120000:
        return
    if out is None:
        out = weights(R, deg)
    A, b, L = feats(R, rows, out)
    print("b", min(b), b.sum(), "constraints", A.shape, A.nnz, flush=True)
    # bounded perturbations in columns to measure sensitivity
    if gap > 0:
        ub = sparse.vstack([A, -A])
        r = linprog(np.ones(len(rows)), ub, np.r_[b, -b] + gap)
    else:
        r = linprog(np.ones(len(rows)), A_eq=A, b_eq=b)
    print(r.message, r.fun, flush=True)
    if r.success and gap == 0:
        y = r.eqlin.marginals
        print("dual", y.min(), y.max(), [round(y[i], 4) for i in range(len(R))])
    return out


if __name__ == "__main__":
    for n in [5, 7, 9, 8]:
        R = (
            np.linspace(1.09, np.sqrt(2) - 1e-8, n)
            if n == 8
            else np.linspace(1.16, 1.36, n)
        )
        t = test(R)
