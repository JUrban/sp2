from group import Group, np
from scipy import sparse as sp
from scipy.sparse.csgraph import connected_components
import sys
import os

g = Group()
v = np.concatenate(g.v[1:])
n = len(v)
d = len(g.v[1])
t = np.load("group.npz")
T = np.concatenate([t["t1"], t["t2"]])
BAS = [0, d]
I = 4 * np.eye(16, dtype=np.int16)


def perm(h):
    return np.r_[g.act(1, h), d + g.act(2, h)].astype(np.int32)


def generate(i):
    idx = i + 1
    x = BAS[i]
    act = np.stack([g.act(idx, h) for h in g.G])
    H = g.stab(idx, t["t" + str(idx)], act, 16)
    A = np.stack([perm(h) for h in H])
    c = t[f"c{idx}1"]
    C = np.r_[c, c.max() + 1 + t[f"c{idx}2"]]
    assert (C[A] == C).all()
    R = np.unique(C, return_index=True)[1]
    u = np.zeros_like(T)
    u[R] = I
    seen = np.zeros(n, bool)
    seen[R] = True
    q = list(R)
    for k in q:
        for a, h in zip(A[:, k], H):
            if not seen[a]:
                q.append(a.item())
                u[a] = (u[k] @ h) // 4
                seen[a] = True
    assert seen.all()
    assert np.array_equal((v[R[C]][:, None] @ u)[:, 0, :] // 4, v)
    np.savez(f"duplex/stab{i}", C=C, R=R, u=u, H=H, A=A)


def next(i, subset):
    f = np.load(f"duplex/stab{i}.npz")
    C, R, u, H, A = [f[k] for k in ("C", "R", "u", "H", "A")]
    use = list(range(len(R))) if subset == [] else subset
    for j in use:
        rng = np.random.default_rng(42 + int(j))
        N = 64
        s = rng.choice(np.where(C == j)[0], size=N)
        k = rng.integers(len(H), size=N)
        V = u[s] @ H[k] @ np.swapaxes(u[A[k, s]], 1, 2) // 16
        assert np.array_equal(v[R[j]] @ V, np.tile(4 * v[R[j]], (N, 1)))
        a = np.stack([perm(h) for h in V])
        M = sp.coo_matrix(
            (np.ones(a.size, dtype=np.int8), (np.tile(np.arange(n), N), a.ravel())), shape=(n, n)
        )
        y, c = connected_components(M, directed=False)
        print("orbits", i, j, y, np.bincount(C[np.unique(c, return_index=True)[1]]), flush=True)
        np.save(f"duplex/{i}stab{j}", c)


if __name__ == "__main__":
    i = int(sys.argv[1])
    if len(sys.argv) == 2:
        generate(i)
    else:
        next(i, [int(x) for x in sys.argv[2:] if x != "all"])
