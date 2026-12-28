from powdr import *


def example(D):
    s = D.s
    n = s.length
    k = s.k
    typ = s.item["types"]
    d = k + 2
    word = np.arange(65536)
    parity = np.zeros(len(word), int)
    for i in range(16):
        parity ^= ((word >> i) & 1) * (i + 16)
    C = word[parity == 0]
    assert len(C) == 2048
    levels = np.array([np.bitwise_count((word >> (k * i)) & ((1 << k) - 1)) for i in range(n)], int)
    pa = multiplier(d)
    a = pa[s.q].sum(1)
    y = pa[levels[:, C]].sum(0)
    b = inverse(a, y)
    x = np.bincount(b, minlength=s.n)
    x[-1] = 2048
    x = x / s.cnt
    # use x and block weight counts to collect ordered pairs C x C
    H = np.zeros((d, d, d), np.int64)
    for j, (u, v, w) in enumerate(typ):
        H[u, v, w] = s.alpha[j]
    code = s.alpha[s.W].sum(1)
    hist = np.zeros(s.size)
    # C x (opp,C), (opp,opp), (opp,C) x C
    for i in range(3):
        K = []
        for j in range(n):
            U = [np.full(len(C), d - 1), np.full(len(C), d - 1), np.full(len(C), d - 1)]
            U[i] = levels[j, C]
            K.append(H[tuple(U)])
        hist += np.bincount(inverse(code, np.sum(K, axis=0)), minlength=s.size) * len(C)
    codes = []
    for i in range(0, len(C), 128):
        Y = C[i : i + 128, None]
        z = np.zeros((len(Y), len(C)), np.int64)
        for row in levels:
            z += H[row[Y], row[C], row[Y ^ C]]
        codes.append(z.ravel())
    Z, N = np.unique(np.concatenate(codes), return_counts=True)
    hist[inverse(code, Z)] += N
    assert hist.sum() == 4096**2
    p = hist / s.w
    assert np.max(abs(p - p[s.index[s.orbit]])) < 1e-12
    D.x[:] = x
    V = D.fw(np.stack([D.g * p, x[D.pair] - p]) * D.w)
    print(
        "known",
        x @ s.cnt,
        "PSD",
        D.project(V, True),
        "affine",
        np.max(abs(D.affine(V, 0) - V)),
        flush=True,
    )
    return V


if __name__ == "__main__":
    k = int(sys.argv[1])
    q = int(sys.argv[2])
    g = float(sys.argv[3])
    step = float(sys.argv[4])
    out = sys.argv[5]
    s = Power(16 // k, k, q)
    D = Move(s, g)
    if q == 2:
        x = s.isok * (1048576 / s.N)
        x[0] = 1.0
        V = D.start(x)
    elif "warm" in sys.argv:
        V = example(D)
    else:
        V = D.start()
    if "test" in sys.argv:
        sys.exit(0)
    D.iterate(int(sys.argv[6]), step, 1.7, log=25, out=out, V=V)
