"""The two-mask equality example as a starting point for the iteration."""

from move import *


def known(D):
    s = D.s
    C, w, R, S, H = read()
    b = np.arange(65536)
    p = np.zeros_like(b)
    for i in range(16):
        p ^= (i + 16) * ((b >> i) & 1)
    words = b[p == 0]
    assert len(words) == 2048
    # select all-zero and all-half masks
    a = np.r_[words & 255, (words & 255) + 256]
    b = np.r_[words >> 8, (words >> 8) + 256]
    freq = np.zeros(s.size)
    for start in range(0, len(a), 128):
        m = H[a[start : start + 128, None], a]
        n = H[b[start : start + 128, None], b]
        freq += np.bincount(fold(m, n).ravel(), minlength=s.size)
    assert np.max(abs(freq - freq[s.index[s.orbit]])) == 0
    x = np.bincount(s.T[:, 2], weights=freq) / s.cnt / 4096
    D.x[:] = x
    p = freq / s.w
    V = D.fw(np.stack([D.g * p, x[D.pair] - p]) * D.w)
    print("known", x @ s.cnt, "PSD", D.project(V, True), "affine", np.max(abs(D.affine(V, 0) - V)))
    return V


if __name__ == "__main__":
    s = Sym()
    g, step, n, rel = map(float, sys.argv[1:5])
    D = Move(s, g)
    V = known(D)
    D.iterate(int(n), step, rel, log=100, out=sys.argv[5], V=V)
