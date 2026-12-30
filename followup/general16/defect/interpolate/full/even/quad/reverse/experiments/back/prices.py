from sample import off, mp, mesh, np, pi


def parts(y):
    y = mp.mpf(y)
    if y < 0.018:
        return (0, 0)
    u, v = off(y).real, -off(y).imag
    h = -4 * v * v / (u * u + v * v)
    phi = mp.arg(mp.mpc(u, v))
    K = (2 * y) ** 6 * (v - u * phi) / (v * v * (u * u + v * v))
    J = (2 * y) ** 6 * 2 * v / (u * u + v * v) ** 2
    return float(4 * K / mp.pi), float((K + (J / 3 - 2 * K) / h) * 16384 / mp.pi)


y, w = mesh(
    [0, 0.04, 0.12, 0.19, 0.3, 0.45, 0.6, 0.75, 1, 1.3, 1.8, 2.5, 4, 6, 9, 13, 16, 19, 21], 22
)
ab = np.array([parts(i) for i in y]) * w[:, None]


def allp(s):
    s = np.asarray(s)
    a, b = (np.exp(-np.pi * s[..., None] * y) @ ab).T
    t = np.sin(np.pi * s / 2)
    return np.array([-t * a, -t * b, b / a, t * (b - 4915.2 * a)])


if __name__ == "__main__":
    s = np.r_[4.25:16.5:0.25, 20, 30, 40, 50, 100]
    print("square f A H G")
    for x, v in zip(s, allp(s).T):
        print("%6.2f" % x, "%12.6g %12.6g %12.6f %12.6g" % tuple(v))
