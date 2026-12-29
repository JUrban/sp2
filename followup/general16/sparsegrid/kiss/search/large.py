import os, numpy as np
from direct import A, X, G, code, U, orb, stabs
import itertools, time


def S5():
    if not os.path.exists("s5.npy"):
        allX = []
        signs = np.array(list(itertools.product([-1, 1], repeat=8)), np.int8)
        even = signs[signs.sum(axis=1) % 4 == 0]
        odd = signs[signs.sum(axis=1) % 4 != 0]
        for f in range(1, 16):
            for b in (0, 1):
                I = [i for i in range(16) if (i & f).bit_count() % 2 == b]
                J = [i for i in range(16) if i not in I]
                for pos in itertools.combinations(J, 3):
                    for y in itertools.product([-2, 2], repeat=3):
                        x = np.zeros((128, 16), np.int8)
                        x[:, I] = odd
                        x[:, pos] = y
                        allX.append(x)
                for i in I:
                    for j in J:
                        for y in (-2, 2):
                            x = np.zeros((128, 16), np.int8)
                            x[:, I] = even
                            x[:, i] *= 3
                            x[:, j] = y
                            allX.append(x)
        Y = np.concatenate(allX)
        assert np.all((Y * Y).sum(1) == 20) and not any(Y.sum(1) % 4)
        np.save("s5.npy", Y)
    Y = np.load("s5.npy")
    assert len(Y) == 2211840
    return Y


V = np.array([A[0], X[0], U])
W = S5()
Z = np.vstack((A, X, W))
N = len(Z)
start = np.r_[0, np.cumsum(list(map(len, [A, X, W])))]
n = np.diff(start)
base = [0, len(A), int(np.flatnonzero(Z @ code == U @ code)[0])]
if __name__ == "__main__":
    print("bases", base, start, flush=True)
    for i, a in enumerate(V):
        h = stabs(a, 5)
        t0 = time.time()
        c, p, s = orb(Z, h)
        assert (s[0:] != 0).all()
        assert np.all(Z @ a == (Z[p] @ a)[c])
        print(
            i,
            time.time() - t0,
            len(p),
            np.bincount(np.searchsorted(start[1:], p + 1)),
            s[:10],
            flush=True,
        )
        np.savez(f"lg{i}.npz", c=c, p=p, s=s, h=h)
