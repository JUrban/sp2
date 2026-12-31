import numpy as np
from sys import argv


def setup(l, chi):
    N = 1 << l
    i = np.arange(1, N, 2, dtype=np.int64)
    y = i.copy()
    for _ in range(5):
        y = (y * (2 - y * i)) & (N - 1)
    z = np.where((i + 1) % 8 <= 2, 1, -1) if chi else np.ones(i.size)

    def T(h):
        f = np.fft.fft(h)
        f[::2] = 0
        f[y] = f[i] * z
        return np.fft.ifft(f).real

    return T


def run(l, chi, C=1.81, n=100):
    N = 1 << l
    T = setup(l, chi)
    x = np.zeros(N)
    x[1 : N // 2 : 2] = 1
    x[N // 2 + 1 :: 2] = -1
    h = x.copy()
    a = []
    for j in range(n):
        v = T(h)
        m = np.max(abs(v))
        a.append(m)
        if m <= C + 1e-8:
            break
        w = h + 1.6 * T(np.clip(v, -C, C) - v)
        h = x * np.maximum(1, x * w)
        if j == n - 1:
            d = w - h
            # trial dual
            print("ratio", np.sum(abs(d)) / np.sum(abs(T(d))), end=" ")
    print(
        l, chi, len(a), np.round(a[:1] + a[3:4] + a[15:16] + a[-1:], 8), np.max(abs(h)), flush=True
    )
    return h


if __name__ == "__main__":
    for l in range(int(argv[1]), int(argv[2])):
        for c in range(2):
            run(l, c, float(argv[3]), int(argv[4]))
