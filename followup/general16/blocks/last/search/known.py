from drl import *


def example(s):
    # Even subsets of F_2^4 with xor zero, repeated in two opposite sectors
    assert sum(s.blocks) == 16
    word = np.arange(65536)
    parity = np.zeros(len(word), int)
    for i in range(16):
        parity ^= ((word >> i) & 1) * (i + 16)
    C = word[parity == 0]
    assert len(C) == 2048
    typ = np.zeros_like(word)
    r = 0
    for k in s.blocks:
        typ = (k + 2) * typ + np.bitwise_count((word >> r) & ((1 << k) - 1))
        r += k
    u = typ[C]
    n = s.n
    x = np.bincount(u, minlength=n)
    x[-1] = 2048
    assert x.sum() == 4096 and x[1:][~s.isok[1:]].sum() == 0
    keys = s.T @ np.array([n * n, n, 1])
    a = np.argsort(keys)

    def collect(v):
        ii = a[np.searchsorted(keys[a], v)]
        assert np.all(keys[ii] == v)
        return ii

    raw = np.zeros(s.size, int)
    for i in range(0, len(C), 128):
        coord = (u[i : i + 128, None] * n + u) * n + typ[C[i : i + 128, None] ^ C]
        raw += np.bincount(collect(coord.ravel()), minlength=s.size)
    for t, count in enumerate(x[:-1]):
        if not count:
            continue
        for v in set(permutations((t, n - 1, n - 1))):
            raw[collect(int(np.dot(v, [n * n, n, 1])))] += count * len(C)
    assert raw.sum() == 4096**2
    assert np.all(raw == raw[s.index[s.orbit]])
    assert np.all(np.bincount(s.T[:, 2], weights=raw) == 4096 * x)
    return x / s.cnt, raw / s.w


def checks(s):
    x, p = example(s)
    for g in (10, 90):
        D = DR(s, g)
        Y = D.fw(np.stack([g * p, x[D.pair] - p]) * D.w)
        assert np.max(abs(D.bw(Y) - np.stack([g * p, x[D.pair] - p]) * D.w)) < 1e-8
        loss, bad = D.project(Y, True)
        D.x[:] = x
        affine = np.max(abs(D.affine(Y, 0) - Y))
        print("known", g, x @ s.cnt, "PSD", loss, bad, "affine", affine)
        assert max(loss, affine) < 1e-7
        Y = D.start()
        V = D.project(Y)
        assert D.project(V, True)[0] < 1e-7
        assert abs(np.sum((V - Y) * V)) < 1.0e-6


if __name__ == "__main__":
    checks(Scheme())
