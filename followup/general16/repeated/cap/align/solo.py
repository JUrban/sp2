from opt import *
import math


def lift(d, h):
    if d < 2:
        return d + 1
    # shifted LP for integral lift. Bound by numerical mesh for now.
    return min(d * (d + 1), int(480))


def dual(w, flags=0):
    # types d,h,K,M. b actual (sample).
    rows = []
    for d, l, h, K, M in profiles():
        if flags & 1:
            # heights for a root slice, experimental
            f = max(1, int(512 // w)) if w < 256 else 1
            L = lift(d, h)
            K = min(f * L, K)
        for b in sorted(set([1, M] + list(range(10, M, 10)))):
            rows.append((d, l, h, K, M, b, 1))
    rows.append((0, 0, 0, 1, 1, 0, 0))
    d, l, h, K, M, b, a = np.array(rows).T
    t = np.ones(len(a))
    L = []
    rhs = []

    def add(f, v):
        L.append(f)
        rhs.append(v)

    # normalize n=4320 by thinning weights consistently
    if flags & 2:
        add(-(b - 512 / 3), 0)
    add(d / K, 16 * (w - 1))
    add(a / (w * K + 2 * b), 1 - 1 / w)
    add(1 / (5040 + 315.0 / 64 * b), 3 / 4)
    if flags & 2:
        add(1 / (1680 + 45 / 32 * b) - 1 / 1920, 0)
    add((1 - a), min(4320, 240 * (256 / w + (w < 256))))
    T = 89040 / 13
    A = 17535 / 1664
    C = 56 / 117
    for q in np.arange(0.05, 3.01, 0.05):
        r = 4320.0
        add((2 * A * q * b + r * C) ** 2 / (T + A * b) - 2 * A * q * q * b, r * r * C)
    # angular weighted J on every subset, J+lambda R to test
    for r in [0.005, 0.05, 0.1, 0.25, 0.5, 1.0]:
        if flags & 2:
            add(
                1 / (1680 + 5040 * r + (45 / 32 + 315 / 64 * r) * b)
                - 1 / (1920 + 4 * 4320 / 3 * r),
                0,
            )
    # count of classes plus offset projection
    for theta in [0.01, 0.03, 0.07, 0.10, 0.15, 0.25, 0.4]:
        g = np.minimum(theta, np.divide(1, K * l, out=a.copy(), where=l > 0))
        v = K * l * g
        add((d + 2 * v - v * v) / K + np.zeros_like(b) - g * g * b / (2 * w), 16 * (w - 1))
    add((d / K) + a / (K + b / (2 * w * np.where(l > 0, l, 1.0) ** 2)), 16 * (w - 1))
    # For profiles with d>=8 no pair possible between them.
    for q in [80, 140, 200, 250, 300, 350, 450, 550, 700]:
        Q = 1 / (5040 + 315 / 64 * b)
        p0 = 1 / (5040 + 315 / 64 * q)
        add((d >= 8) * b * (Q - p0) ** 2 - (d < 8) * b * (Q - p0) ** 2, 0.0) if False else None
        # (x-y)^2 >= .5(x-p)^2 -(y-p)^2
        add(Q + 315 / 64 * b * np.where(d >= 8, 0.5, -1) * (Q - p0) ** 2, 0.75)
    for q in [600, 1100, 1500, 2000, 2400]:
        Q = a / (w * K + 2 * b)
        p0 = 1 / q
        add(Q + 2 * b * np.where(d >= 8, 0.5, -1) * (Q - p0) ** 2, 1 - 1 / w)

    def opt():
        return so.linprog(-t, np.asarray(L), rhs, options={"threads": 1, "presolve": True})

    Z = opt()
    print("W", w, "N", -Z.fun, "m", Z.x @ b / (-Z.fun), flush=True)
    for i in np.where(Z.x > 1e-5)[0]:
        print(
            "  d %2d h %5.2f sites %9.3f k<=%d   m %.3f/%d" % (d[i], h[i], Z.x[i], K[i], b[i], M[i])
        )
    return Z


if __name__ == "__main__":
    for w in [16, 32, 64, 128, 256]:
        dual(w, int(sys.argv[1]) if len(sys.argv) > 1 else 0)
