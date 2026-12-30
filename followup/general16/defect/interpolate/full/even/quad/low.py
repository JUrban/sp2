"""Exact coefficient and tail checks for the two low frequency inequalities."""

from fractions import Fraction as F

N = 18


def poly(*coeff):
    return list(map(F, coeff[:N])) + [F(0)] * max(N - len(coeff), 0)


def add(*xs):
    return [sum(c) for c in zip(*xs, strict=True)]


def scale(a, k):
    return [x * k for x in a]


def sub(x, y):
    return add(x, scale(y, -1))


def mul(*xs):
    a = xs[0]
    for b in xs[1:]:
        a = [sum(a[k - j] * b[j] for j in range(k + 1)) for k in range(N)]
    return a


def inverse(x):
    a = [1 / x[0]]
    for n in range(1, N):
        a.append(-a[0] * sum(a[n - j] * x[j] for j in range(1, n + 1)))
    return a


def logarithm(x):
    assert x[0] == 1
    tmp = mul([i * g for i, g in enumerate(x)], inverse(x))
    return [F(0)] + [tmp[i] / i for i in range(1, N)]


def series():
    # a0 = theta_2^4 / (16 q)
    u = poly(*(sum(n * (n + 1) == k for n in range(N)) for k in range(N)))
    v = poly(*(sum(n * n == k for n in range(-N, N + 1)) for k in range(N)))
    a0 = mul(u, u, u, u)
    a = mul(poly(0, 16), a0)
    b = mul(v, v, v, v)
    c = [(-1) ** i * k for i, k in enumerate(b)]
    assert add(a, c) == b
    S = add(a, b)
    R = inverse(mul(a0, b, c))
    t = mul(a, b, inverse(mul(c, c)))
    V = mul(S, inverse(c))
    L = logarithm(mul(a0, inverse(b)))
    X1 = mul(R, V, sub(poly(1), scale(t, 2)))
    X0 = add(mul(R, sub(poly(-2), mul(V, L)), sub(poly(1), scale(t, 2))), scale(R, F(1, 3)))
    Y1 = mul(R, inverse(c), add(poly(1), scale(t, 6)))
    Y0 = sub(scale(mul(R, S, inverse(mul(c, c))), -3), mul(Y1, L))
    Z1 = [(1 - i) * y for i, y in enumerate(Y1)]
    Z0 = add(Y1, [(1 - i) * y for i, y in enumerate(Y0)])
    return X1, X0, Y1, Y0, Z1, Z0


def tail(r, d):
    # Bound 5*10^7 sum (n+1) 5^n q^(n-d)(1+L), q<=1/r.
    z = F(5, r)
    return 10**8 * r**d * z**N * ((N + 1) / (1 - z) + z / (1 - z) ** 2)


def signed_bound(p, r):
    return p[0] + sum(min(0, x) / r**j for j, x in enumerate(p) if j)


def product(u, v):
    ans = [F(0)] * (len(u) + len(v) - 1)
    for i, x in enumerate(u):
        for j, y in enumerate(v):
            ans[i + j] += x * y
    return ans


def check(data):
    x, b, y, f, z, h = data
    assert x[:2] == [1, 0] and b[:2] == [F(-5, 3), 72]
    assert y[:2] == [1, 104] and f[:2] == [-3, -112]
    assert z[:2] == [1, 0] and h[:2] == [-2, 104]
    # 16 q (13 X - 54 Z) = A L + B
    A = sub(scale(x, 13), scale(z, 9))
    B = sub(scale(b, 13), scale(h, 9))
    assert A[:2] == [4, 0] and B[:2] == [F(-11, 3), 0]
    assert min(A[2:]) > 0
    # Multiply the log lower bound by (1+16q), divide by q^2
    P = add(product(A[2:], [2, -32]), product(B[2:], [1, 16]))
    print("upper ratio", "constant", P[0], "lower bound floor", int(signed_bound(P, 39)))
    assert signed_bound(P, 39) > 60
    # 16 q (6 Z - X) = A L + B.
    A = sub(z, x)
    B = sub(h, b)
    assert A[:2] == [0, 0] and B[:2] == [F(-1, 3), 32]
    assert max(A[2:]) < 0
    # Multiply log upper bound by 96q(1+16q) and divide by q^2.
    P = add(product(A[2:], [1, 144, -2304, -4096]), product(B[1:], [96, 1536, 0]))
    print("lower ratio", "constant", P[0], "lower bound floor", int(signed_bound(P, 23)))
    assert signed_bound(P, 23) > 900
    for r, d in [(39, 2), (23, 1)]:
        print("r", r, "d", d, "tail upper bound", tail(r, d))
        assert tail(r, d) < 1
    print("both tests passed")


if __name__ == "__main__":
    check(series())
