from analyze import *
from geometry import singular, frames
from collections import defaultdict
from functools import lru_cache
import numpy as np
from itertools import permutations


def colored(t):
    # affine dependency supports + matrix of squared distance parities
    N = len(t)
    dep = [
        g
        for g in range(1, 1 << N)
        if g.bit_count() % 2 == 0 and not reduce(xor, (t[i] for i in range(N) if g >> i & 1), 0)
    ]
    colors = [
        (sum(Q[a ^ b] for b in t), tuple(sorted(g.bit_count() for g in dep if g >> i & 1)))
        for i, a in enumerate(t)
    ]
    return dep, colors


def match(a, b):
    if len(a) != len(b):
        return
    da, ca = colored(a)
    db, cb = colored(b)
    if sorted(ca) != sorted(cb):
        return

    def dfs(s):
        i = len(s)
        if i == len(a):
            if all(sum(1 << s[j] for j in range(len(s)) if g >> j & 1) in db for g in da):
                return s
            return
        for u in range(len(a)):
            if (
                u not in s
                and ca[i] == cb[u]
                and all(Q[a[i] ^ a[j]] == Q[b[u] ^ b[k]] for j, k in enumerate(s))
            ):
                ans = dfs(s + [u])
                if ans:
                    return ans

    return dfs([])


def reps():
    D = []
    counts = Counter()
    for line in open(w / "left.res"):
        t = list(map(int, line.split()))
        i = next((i for i, b in enumerate(D) if match(t, b)), len(D))
        counts[i] += 1
        if i == len(D):
            D.append(t)
    return list(zip(D, counts.values()))


def options(T):
    D = []
    for z in range(256):
        out = [t for t in T if Q[t ^ z]]
        if len(out) != 2:
            continue
        c, h = out
        L = [t for t in T if t not in out and t != z]
        if Q[c ^ h] or any(z ^ u ^ v in out for u, v in combinations(L, 2)):
            continue
        cells = defaultdict(list)
        for t in L:
            cells["ACB"[Q[t ^ c] + Q[t ^ h]]].append(t ^ z)
        key = tuple(len(cells[x]) for x in "BCA")
        D.append((key, z, c ^ z, h ^ z, dict(cells)))
    return sorted(D)


R = dict(zip(singular, frames()))


@lru_cache(None)
def outer(c):
    i = next(s for s in singular if s ^ c in R)
    A, B = R[i], R[i ^ c]
    v = A[:, None] + B
    U = v[A @ B.T == -4]
    assert len(U) == 512
    return U


def cubes(pair):
    _, z, c, h, cells = pair
    V = np.vstack([outer(c), outer(h)])
    U = R[h ^ c]
    supports = (V @ U.T == 8) | (V @ U.T == -8)
    _, indices = np.unique(supports, axis=0, return_inverse=True)
    assert len(set(indices.tolist())) == 16
    return [V[indices == i] for i in range(16)]


def graph(pair, V):
    A = []
    tags = []
    w = []
    for kind, labels in pair[-1].items():
        for l in labels:
            U = R[l]
            values = U @ V.T
            m = (values > 4).sum(1)
            assert all(i in {"A": [0, 8], "B": [0, 16], "C": [7]}[kind] for i in m), (
                kind,
                l,
                m.tolist(),
            )
            A.extend(U[m > 0])
            tags.extend([(kind, l, r) for r in np.where(m > 0)[0]])
            w.extend([dict(A=12, B=4, C=3)[kind]] * int((m > 0).sum()))
    X = np.vstack([A, V])
    w = np.array(w + [3] * 64)
    G = X @ X.T
    mask = G.diagonal()[:, None] + G.diagonal() - 2 * G < 32
    np.fill_diagonal(mask, 0)
    return tags, w, mask


def lp(pair, V):
    from scipy.optimize import milp, Bounds, LinearConstraint
    import scipy.sparse as sp

    tags, w, M = graph(pair, V)
    i, j = np.where(np.triu(M))
    A = sp.coo_matrix(
        (np.ones(2 * len(i)), (np.arange(len(i)).repeat(2), np.column_stack([i, j]).ravel())),
        shape=(len(i), len(w)),
    ).tocsc()
    out = milp(
        -w,
        integrality=1,
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(A, -np.inf, 1),
        options={"time_limit": 4, "mip_rel_gap": 0},
    )
    return (
        -out.fun,
        -out.mip_dual_bound,
        Counter(t[0] for t, v in zip(tags, out.x) if v > 0.5),
        sum(out.x[-64:]),
    )


if __name__ == "__main__":
    D = reps()
    print("classes", len(D))
    for i, (t, count) in enumerate(D):
        p = options(t)[0]
        print(i, t, count, p, flush=True)
    open("reps", "w").write("".join(" ".join(map(str, t)) + "\n" for t, _ in D))
