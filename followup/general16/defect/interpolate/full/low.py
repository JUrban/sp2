"""Exact coefficient test. Only uses Python standard library."""

# Truncate each series in q = exp(pi i z).
N = 160


def add(*args):
    return [sum(c) for c in zip(*args, strict=True)]


def scale(v, k):
    return [k * a for a in v]


def polysub(v, w):
    return add(v, scale(w, -1))


def half(v, n):
    assert all(x % n == 0 for x in v)
    return [x // n for x in v]


def mul(*args):
    a = args[0]
    for b in args[1:]:
        c = [0] * (N + 1)
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b[: N - i + 1]):
                    if y:
                        c[i + j] += x * y
        a = c
    return a


def monomial(d, k=1):
    return [k * (j == d) for j in range(N + 1)]


def theta(n, f):
    d = [0] * (N + 1)
    for k in range(-N, N + 1):
        m = f(k)
        assert m >= 0
        if m <= N:
            d[m] += 1
    return mul(*([d] * n))


def check():
    one = monomial(0)
    # a = theta_2^4, b = theta_3^4, c = theta_4^4
    a = mul(monomial(1), theta(4, lambda i: i * (i + 1)))
    b = theta(4, lambda i: i * i)
    c = [(-1) ** i * x for i, x in enumerate(b)]
    assert a == polysub(b, c)
    # E8 using the even-weight condition on integers or half-integers.
    # In the half-integer part changing the sign of one coordinate interchanges parities.
    aa, bb, cc = [mul(x, x) for x in (a, b, c)]
    E8 = half(add(aa, bb, cc), 2)
    E16 = mul(E8, E8)
    # Binary model with extended Hamming checks, count the words directly.
    counts = [0] * 17
    for v in range(1 << 16):
        if v.bit_count() % 2:
            continue
        s = 0
        for i in range(16):
            if (v >> i) & 1:
                s ^= i
        if not s:
            counts[v.bit_count()] += 1
    assert sum(counts) == 2048
    even = theta(1, lambda j: 4 * j * j)
    odd = theta(1, lambda j: (2 * j + 1) ** 2)
    h = mul(monomial(4), theta(16, lambda j: 4 * j * j + 2 * j))
    bw = scale(h, 2048)
    for i, k in enumerate(counts):
        if k:
            bw = add(bw, scale(mul(*([even] * (16 - i) + [odd] * i)), k))
    assert all(u == v == 0 for u, v in zip(E16[1::2], bw[1::2]))
    e = E16[::2]
    w = bw[::2]
    print("first shells E8 x E8", e[:5])
    print("first shells BW", w[:5])
    # Coefficients from the moving-pole formula
    a0 = polysub(one, mul(bb, cc))
    a00 = mul(aa, add(cc, bb))
    a01 = half(mul(aa, b, c), 16)
    b0 = mul(aa, bb)
    b00 = polysub(one, mul(cc, add(aa, bb)))
    b01 = polysub(monomial(1), half(mul(a, b, cc), 16))
    assert all(not any(x[1::2]) and x[0] == 0 for x in (a0, a00, a01))
    assert all(x[0] == x[1] == 0 for x in (b0, b00, b01))
    # Insert in the three Poisson formulas separately for each basis family.
    for n in range(1, N // 2 + 1):
        es = e[n // 2] if not n % 2 else 0
        r, s, t = a0[2 * n], a00[2 * n], a01[2 * n]
        assert r + e[n] == s
        assert 16 * (r + w[n]) == s
        assert 256 * (r + es) == s + 480 * t
        if n >= 2:
            r, s, t = b0[n], b00[n], b01[n]
            assert r == s + es
            assert 16 * r == s + w[n]
            assert 256 * r == s + 480 * t + e[n]
    # The corresponding C coefficients are identically zero at these three places.
    print(
        "checked three relations each for", N // 2, "physical and", N // 2 - 1, "reciprocal columns"
    )
    assert a0[2] == 32 and a0[4] == -480 and 120 * a0[2] - a0[4] == 4320
    assert 120 * a00[2] - a00[4] == 0 and 120 * a01[2] - a01[4] == 2048
    print("contact derivative verified")


if __name__ == "__main__":
    check()
