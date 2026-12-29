import numpy as np, scipy.sparse as sp, itertools, os
from scipy.optimize import linprog


def axes():
    # 4 times axes
    A = []
    for i in range(16):
        for s in [-4, 4]:
            x = np.zeros(16, np.int8)
            x[i] = s
            A.append(x)
    for i, j, k, l in itertools.combinations(range(16), 4):
        if i ^ j ^ k ^ l == 0:
            for signs in itertools.product([-2, 2], repeat=4):
                x = np.zeros(16, np.int8)
                x[[i, j, k, l]] = signs
                A.append(x)
    for mask in range(65536):
        if mask.bit_count() % 2:
            continue
        w = np.array([i for i in range(16) if mask >> i & 1], int)
        if np.bitwise_xor.reduce(w, initial=0) == 0:
            x = np.ones(16, np.int8)
            x[w] = -1
            A.append(x)
    return np.array(A)


def frames(A):
    # A/4 and A'/4 in same frame iff 2a-2a' in 2G iff a-a' in G
    # fingerprint by periods
    aff = np.array(
        [[((f & i).bit_count() + b) % 2 for i in range(16)] for f in range(16) for b in range(2)],
        np.int8,
    )

    def label(a):
        u = (a - a % 2) // 2
        w = np.min(((u + aff) % 2) @ (1 << np.arange(16)))
        return a[0] % 2, int(w), int(a.sum()) % 8

    keys = [label(a) for a in A]
    _, F, C = np.unique(keys, axis=0, return_inverse=True, return_counts=True)
    assert len(C) == 135 and np.all(C == 32), (len(C), C[:20])
    return F.reshape(-1)


def roots():
    # 2 times roots
    P = []
    for i, j in itertools.combinations(range(16), 2):
        for s in itertools.product([2, -2], repeat=2):
            x = np.zeros(16, np.int8)
            x[[i, j]] = s
            P.append(x)
    for f in range(1, 16):
        for b in range(2):
            H = [i for i in range(16) if (f & i).bit_count() % 2 == b]
            for s in itertools.product([1, -1], repeat=8):
                if sum(s) % 4 == 0:
                    x = np.zeros(16, np.int8)
                    x[H] = s
                    P.append(x)
    return np.array(P)


def build():
    if os.path.exists("base.npz"):
        d = np.load("base.npz")
        return [d[x] for x in ("A", "F", "P", "Y", "I")]
    import shell

    A = axes()
    F = frames(A)
    P = roots()
    Y = shell.make()
    I = []
    for y in np.array_split(Y, 64):
        v = y.astype(np.float32) @ A.astype(np.float32).T
        assert np.max(v) == 8
        mask = v == 8
        assert ((mask).sum(axis=1) == 135).all()
        J = np.where(mask)[1].reshape(-1, 135)
        assert np.all(np.sort(F[J], axis=1) == np.arange(135))
        I.append(J.astype(np.int16))
    I = np.concatenate(I)
    print(A.shape, P.shape, Y.shape, I.shape)
    np.savez("base.npz", A=A, F=F, P=P, Y=Y, I=I)
    return A, F, P, Y, I


A, F, P, Y, I = build()
