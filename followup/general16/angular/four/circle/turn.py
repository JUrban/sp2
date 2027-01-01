"""Step coefficients for pair-indexed spherical functions in the circle basis."""

from math import comb, sqrt
from fractions import Fraction as Q
from functools import lru_cache


@lru_cache(maxsize=None)
def dim(p, q, n=16):
    def h(k):
        return comb(n + k - 1, k) - (comb(n + k - 3, k - 2) if k >= 2 else 0) if k >= 0 else 0

    return h(p) * (h(q) + h(q - 2)) - (h(p + 1) + h(p - 1)) * h(q - 1)


@lru_cache(maxsize=None)
def step(x, y, via=0):
    """With a child (x,y) of (p,q), return (p,q,g,rows).
    Each row gives the shifts t, the coefficients v0 and v1 of C,
    the coefficient due to (p-1,q), that due to (p,q-1) and the norm d.
    The two lower terms carry the corresponding dimension ratios.

    The default comes from raising p if x>y and from raising q otherwise.
    """
    assert x >= y >= 0 and x
    raising_p = (x > y) != bool(via)
    p, q = (x - 1, y) if raising_p else (x, y - 1)
    assert p >= q >= 0
    l = p - q
    d = norm(p, q)
    e = norm(p - 1, q) if p > q else ()
    f = norm(p, q - 1) if q else ()
    A = Q(dim(p - 1, q), dim(p, q)) if e else 0
    B = Q(dim(p, q - 1), dim(p, q)) * Q(l + 1, l + 2) if f else 0
    G = 1 if raising_p else Q(l + 1, l)
    rows = []
    for z in range(x - y + 1):
        t = z + (not raising_p)
        v0, v1 = (int(t <= l), int(t > 0)) if raising_p else (Q(t, l + 1), Q(t - l - 1, l + 1))
        a = b = r = Q(0)
        for k, v in enumerate((v0, v1)):
            if not v:
                continue
            i = t - k
            r += v * v * d[i]
            if e and 0 < t <= l:
                # coefficient from parent's lowering to (p-1,q)
                a += v * Q(t if not k else l + 1 - t, l) * d[i] / e[t - 1]
            if f:
                # coefficient from parent's lowering to (p,q-1)
                b += v * (1 if k else -1) * d[i] / f[t]
        if a:
            r -= A * a * a * e[t - 1]
        if b:
            r -= B * b * b * f[t]
        assert r > 0, (p, q, t, r)
        rows.append((t, v0, v1, a, b, r * G))
    return p, q, (G, A, B), rows


@lru_cache(maxsize=None)
def norm(p, q):
    if p == q == 0:
        return (Q(1),)
    return tuple(r[-1] for r in step(p, q)[-1])


def matrix(x, y):
    # Coefficients in orthonormal coordinates
    p, q, (G, A, B), rows = step(x, y)
    d = norm(p, q)
    e = norm(p - 1, q) if p > q else ()
    f = norm(p, q - 1) if q else ()
    L = []
    for t, v0, v1, a, b, r in rows:
        L.append(
            [
                float(v0) * sqrt(G * d[t] / r) if v0 else 0.0,
                float(v1) * sqrt(G * d[t - 1] / r) if v1 else 0.0,
                float(a) * sqrt(G * A * e[t - 1] / r) if a else 0.0,
                float(b) * sqrt(G * B * f[t] / r) if b else 0.0,
            ]
        )
    return p, q, L


if __name__ == "__main__":
    for x in range(1, 21):
        for y in range(x + 1):
            t = norm(x, y)
            if 0 < y < x:
                assert t == tuple(r[-1] for r in step(x, y, 1)[-1]), (x, y, t, step(x, y, 1))
            assert t == t[::-1]
            if x < 6:
                print(x, y, dim(x, y), [str(a) for a in t])
    print("agrees to 20")
