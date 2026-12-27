"""Independent check of the signed modular prices, using Python integers only
apart from diagnostic printing. Interpolate amplitudes directly by convexity.
"""

from scalar import (
    B,
    bits,
    F,
    pi,
    H,
    up,
    downscaled,
    upscale,
    interval,
    mullo,
    mulhi,
    absmul,
    invpos,
    expminus,
    power,
    root,
)
from math import factorial
from pathlib import Path
import json

J = 208
T = J + 6
N = 32768
u = F(208, 1000)
err = F(1, 10**13)


def add(*a):
    return [sum(c) for c in zip(*a)]


def times(*a):
    g = [1] + [0] * (T - 1)
    for r in a:
        z = [0] * T
        for i, x in enumerate(r):
            if x:
                for j, y in enumerate(g[: T - i]):
                    if y:
                        z[i + j] += x * y
        g = z
    return g


def scale(a, c):
    return [x * c for x in a]


def divide(a, b):
    v = []
    for i in range(J):
        v.append(F(a[i] - sum(b[i - j] * c for j, c in enumerate(v)), b[0]))
    return v


def data():
    assert expminus(pi[0] // 2, up(pi[1], 2))[1] < downscaled(u)
    d = F(3, 10)
    bottom = F(38, 100000)
    assert (1 - 2 * d / (1 - d)) ** 4 > bottom and (1 + 2 * d / (1 - d)) ** 4 < 12
    assert (
        16 * d * (1 - d * d / (1 - d * d)) ** 4 > 3 and 16 * d * (1 + d * d / (1 - d * d)) ** 4 < 8
    )
    assert sum(F(2**j, factorial(j)) for j in range(7)) > 7
    assert 16**2 + F(2, 9) * 16 + F(1, 126) < 260 and F(16, 6) + F(11, 540) < 3
    assert (260 * (24 * 16 + 16) + 8 * 3) / (9 * bottom**2) < 10**12
    assert 48 * 260 / (9 * bottom**2) < 10**12
    assert 10**12 * u ** (J - 5) * J / d**J / (1 - u / d * F(J + 1, J)) < err
    assert expminus(4 * B, 4 * B)[1] < downscaled(F(2, 1000) * 16)
    assert F(2, 9) * F(77, 30) > F(2, 5) + (1 + 13 * u**2 / 10000) / 6
    assert F(13, 16) * F(2, 1000) * F(11, 540) < F(2, 5)
    b = [0] * T
    aa = [0] * T
    for j in range(-15, 15):
        if j * j < T:
            b[j * j] += 1
        aa[j * (j + 1)] += 1
    # a = q * aa^4
    a = [0] + times(aa, aa, aa, aa)[:-1]
    b = times(b, b, b, b)
    c = add(b, scale(a, -1))
    assert all(v == (-1) ** j * b[j] for j, v in enumerate(c))
    log = [0] * T
    for j in range(1, T, 2):
        for k in range(j, T, j + j):
            log[k] -= F(16, j)
    # First form C and D at k=0, then apply the rational modification.
    bc = times(b, c)
    aa = times(a, a)
    top = add(times(log, add(b, c)), scale(a, 2))
    ans = []
    for k in (1, 2):
        p = 2 * k + 2
        if k == 1:
            P = add(scale(aa, F(1, 10)), bc)
            R = scale(aa, F(1, 6))
        else:
            P = add(times(bc, bc), scale(times(bc, aa), F(2, 9)), scale(times(aa, aa), F(1, 126)))
            R = add(scale(times(aa, bc), F(1, 6)), scale(times(aa, aa), F(11, 540)))
        num = add(times(P, top), times(a, R))
        den = times(bc, *([a] * p))
        assert not any(num[:p]) and not any(den[:p])
        C = divide(num[p:], den[p:])
        D = divide(scale(times(add(b, c), P), 2), den[p:])
        assert not any(C[: p - 1] + C[::2] + D[1::2])
        assert -C[p - 1] > 0 and (p - 1) * (-C[p - 1]) > err + sum(
            j * abs(C[j]) * u ** (j - p + 1) for j in range(p, J)
        )
        if k == 2:
            assert [v * 4194304 for v in D[0:7:2]] == [1, F(368, 9), F(17540, 21), F(243200, 21)]
            assert F(243200, 21) + 4320 * F(368, 9) + 61440 == 4194304 * (F(2, 126) + F(2, 9)) / 4
            assert 64 * (err + sum(abs(C[j]) * u ** (j - 5) for j in range(5, J))) < 260
            assert 5 * err + sum(
                (abs(C[j]) * u**p + F(22, 7) * abs(D[j])) * u**j for j in range(J)
            ) < F(1, 10000)
        else:
            assert [v * 16384 for v in D[0:5:2]] == [1, F(168, 5), F(2976, 5)]
        ans.append((k, C, D))
    return ans


def tabulate(k, C):
    # Derivative check above allows endpoint enclosures of the whole signed kernel.
    # A shorter expansion is sufficient for the actual endpoint values.
    p = 2 * k + 2
    tail = upscale(sum(abs(C[j]) * u ** (j - p + 1) for j in range(46, J)) + err)
    assert tail < upscale(F(1, 10**8))
    coeff = [interval(-C[j] * (-1) ** ((j - p + 1) // 2)) for j in range(p - 1, 46, 2)]
    low = []
    high = []
    for i in range(N + 1):
        if not i:
            low.append(0)
            high.append(0)
            continue
        z = expminus(pi[0] * N // (2 * i), up(pi[1] * N, 2 * i))
        zz = power(z, 2)
        r = (0, 0)
        for a, b in reversed(coeff):
            x, y = absmul(r, zz)
            r = (a + x, b + y)
        y = absmul((r[0] - tail, r[1] + tail), power(z, p - 1))
        assert y[0] >= 0
        low.append(y[0] * 64 * i**6 // (2 * N) ** 6)
        high.append(up(y[1] * 64 * i**6, (2 * N) ** 6))
    return low, high


def plus(a, b):
    return a[0] + b[0], a[1] + b[1]


def curve(k, C, D, indices):
    lo, hi = tabulate(k, C)
    p = 2 * k + 2
    # Integrate the series at infinity. Treat even and odd powers separately.
    terms = []
    for j in range(J):
        if C[j]:
            r = absmul(interval((-1) ** (k + (j + 1) // 2) * C[j]), invpos(pi))
            terms.append((j, r))
        if D[j]:
            terms.append((j - p, interval((-1) ** (j // 2) * D[j])))
    values = {}
    for s in indices:
        v = expminus(
            pi[0] * s.numerator // (s.denominator * 2 * N),
            up(pi[1] * s.numerator, s.denominator * 2 * N),
        )
        # For step i, lower = K(i-1) v^i, upper = K(i) v^(i-1).
        a = 0
        for w in lo[-2::-1]:
            a = ((a + w) * v[0]) >> bits
        b = 0
        for w in hi[:0:-1]:
            b = w - ((-b * v[1]) >> bits)
        I = a // (2 * N), up(b, 2 * N)
        for j, r in terms:
            x = (s + j) / 2
            y = expminus(
                pi[0] * x.numerator // x.denominator, up(pi[1] * x.numerator, x.denominator)
            )
            val = absmul(
                r,
                (
                    y[0] * x.denominator // (2 * x.numerator),
                    up(y[1] * x.denominator, 2 * x.numerator),
                ),
            )
            I = plus(I, val)
        bb = upscale(5 * err)
        x = (s - p) / 2
        error = mulhi(
            bb,
            expminus(pi[0] * x.numerator // x.denominator, up(pi[1] * x.numerator, x.denominator))[
                1
            ],
        )
        I0 = absmul((I[0] - error, I[1] + error), invpos(pi))
        assert I0[0] > 0
        values[s] = tuple(t * 2 ** (7 + 8 * k) for t in I0)
    print("Signed kernel", k, "with", len(indices), "positive node brackets", flush=True)
    return values


def sin_normalized(r, n):
    # sin(pi*r/(2*n)), 0<=r<=n. Bound the Taylor coefficients separately.
    a = pi[0] * r // (2 * n)
    b = up(pi[1] * r, 2 * n)
    x, y = 0, 0
    for j in range(13):
        i = 2 * j + 1
        den = factorial(i) * B ** (i - 1)
        if j % 2:
            x -= up(b**i, den)
            y -= a**i // den
        else:
            if j < 12:
                x += a**i // den
            y += up(b**i, den)
    return x, y


def assess(curves):
    rec = json.loads(Path(__file__).with_name("flow.json").read_text())
    for step, l, h in [(32, 12, 16), (8, 16, 36)]:
        split = 64
        m = step * split
        sc = [sin_normalized(i, m) for i in range(m + 1)]

        def sine(j):
            k, t = divmod(j, m)
            x, y = sc[t] if k % 2 == 0 else sc[m - t]
            return (x, y) if k % 4 < 2 else (-y, -x)

        def ratio(c, s, j):
            # upper at the left endpoint, lower at the right by decrease.
            q = F(1, step)
            a, b = c[s]
            x, y = c[s + q]
            low = max(
                a + (j + 1) * (a - c[s - q][1]) // split,
                x + (split - j - 1) * (x - c[s + 2 * q][1]) // split,
            )
            high = b + up(j * (y - b), split)
            return low, high

        maxhigh = -B
        previous = H(F(l))
        for i in range(l * step, h * step):
            s = F(i, step)
            cap = 480 if l == 16 else next(row[2] for row in rec if row[0] <= i < row[1])
            for j in range(split):
                left = i * split + j
                right = left + 1
                A = ratio(curves[0], s, j)
                C = ratio(curves[1], s, j)
                y = H(F(right, m))
                w = [*sine(left), *sine(right)]
                v = max(t * u for t in (71 * A[0] - 100 * C[1], 71 * A[1] - 100 * C[0]) for u in w)
                # F is at most v / (100 B^2).
                lim = max(up(10**6 * v, 100 * B * z) for z in [y[0], previous[1]])
                assert lim < 1000 * cap, (left, m, lim, cap)
                previous = y
                if l == 16:
                    maxhigh = max(maxhigh, lim)
        print("Plain convexity passed from", l, "to", h, "on", (h - l) * m, "intervals")
        if l == 16:
            print("Upper coefficient in millionths", maxhigh)


def envelope():
    # Finite sums for the Gaussian moments at distance 6.
    for k in [1, 2]:
        a = 1 + 2 * k

        def rt(x):
            return F(root(downscaled(x)), B)

        d = 6
        s = F(136, 25)
        b = F(pi[0], B)
        v = rt(a)
        w = v + F(2, B)
        mu = b * v
        h = w / (2 * d)
        assert v * v <= a < w * w and mu > s and d * b > s + F(15, 2 * d)

        def ex(x):
            return F(expminus(*interval(x))[1], B)

        def moment(n):
            return (
                sum(
                    F(factorial(n + j), factorial(j) * factorial(n - j)) / (2 * mu * d) ** j
                    for j in range(n + 1)
                )
                * h**n
                / d
            )

        x = F(188) if k == 1 else F(260)
        y = F(75, 10**5) if k == 1 else F(1, 10000)
        q = x / 2 * (moment(6) * (rt(h) + F(2, B)) + moment(7) / rt(v / (2 * d))) * ex((mu - s) * d)
        r = b * (d * d - 2 * k - 2)
        q += y * ex(r / 2 - s * d) / r
        q *= F(2 ** (7 + 8 * k), 1) / b * (F(71, 100) if k == 1 else 1)
        assert q * d**7 * (rt(d) + F(2, B)) < F(48, 100) * 2500000
    print("Both tails verified")


if __name__ == "__main__":
    envelope()
    indices = sorted(
        set(F(j, n) for n, l, h in [(32, 12, 16), (8, 16, 36)] for j in range(l * n - 1, h * n + 2))
    )
    assess([curve(*triple, indices) for triple in data()])
    print("Independent Fourier price check passed")
