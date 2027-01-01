"""Replay the lower mass version of the single-grid test with rational arithmetic."""

from fractions import Fraction as Q
import runpy
import sys

if not __debug__:
    sys.exit("Run with assertions enabled")

m = Q("31.79")
c = Q("25.6")
a = Q("27.70")


def start():
    print("Mass from exterior comparisons")
    F = Q("11.99")
    for k, target in [(128, Q("15.40")), (1024, Q("15.896"))]:
        C = 258
        assert F > Q(3 * C, k)
        loss = (C - F) / (12 * (F - Q(3 * C, k)) ** 2)
        assert Q("15.998") - loss > target
        print("order", k, "from", F, "upper loss", loss, "new lower", target)
        F = target
    assert m * (Q(1, 2) + Q(1, 65536)) < F
    assert 65536 > 2**15
    assert Q(40, 32768) + Q(5, 4) * (1 + Q(7, 12)) < 2
    assert Q(40, 32768) + 1 + Q(7, 12) * Q(5, 3) < 2
    assert 64 * (32 + 31) ** 2 <= 255 * 32**2
    # Polynomial lower bound on squared sinc.
    assert Q(40, 9) - Q(1000, 4 * 315) > Q(18, 5)
    assert (Q(18, 5) * Q(4, 27) - 6) ** 2 - 4 * Q(26, 3) * (1 - Q(18, 5) / 27) == -Q(4, 25)


def initial():
    print("Seed 10.17")
    rows = [
        ("31.79", 4, "6.15", "21.69", "19.49", 0, 0, 0),
        ("20.27", "1.415", "2.5", "15.28", "15.27", 1, 0, 0),
        ("15.27", ".708", "1.7", "13.00", "11.87", 2, 0, 0),
        ("11.87", ".158", 1, "11.57", "9.87", 9, 27, 18),
        ("11.87", ".354", "2.2", "11.56", "7.47", 4, 36, 8),
        ("15.49", Q(4, 5), 4, "14.20", "7.49", 0, 35, 20),
        ("15.49", Q(4, 3), "4.5", "14.20", "6.49", 0, 42, 12),
        ("14.20", Q(2, 3), "1.5", "11.85", "11.20", 3, 0, 0),
        ("11.20", Q(1, 3), "2.4", "10.98", "6.40", 6, 45, 12),
    ]
    assert Q("21.69") - Q("1.415") >= Q("20.27")
    assert Q("19.49") - 4 == Q("15.49")
    for i, (s, l, t, x, y, g, b, f) in enumerate(rows):
        s, l, t, x, y = map(Q, (s, l, t, x, y))
        r = t / l
        assert r > 1
        B = 1 / (1 + r * r) if r >= 2 else 1 / (4 * r - 3)
        assert s * (1 - B) >= x and s - 2 * t >= y
        if g:
            assert x - Q(19, 4 * g) > Q("10.17")
        if b:
            assert Q(256, b) + Q(2, f) < y
        print(i, x, y)
    assert Q("1.415") ** 2 > 2
    for g, l in [(2, ".708"), (9, ".158"), (4, ".354")]:
        assert (g * Q(l)) ** 2 > 2


def descent():
    # Reuse the search for proposed numbers, then check every bound below.
    suggest = runpy.run_path("../last/descent.py")["table"]
    suggest.__globals__["m"] = 31790
    keys = [d for d in range(1, 2705) if d % 4 < 2]
    base = {2: Q(1), 3: Q("1.155"), 4: Q("1.415"), 5: Q("1.704")}
    assert 3 * base[3] ** 2 > 4 and base[4] ** 2 > 2
    assert (5 - 8 / base[5] ** 2) ** 2 > 5 and 5 - 8 / base[5] ** 2 > 0
    price = {}
    for d in keys:
        choices = [Q()]
        for k in range(2, 53):
            if d % (k * k) == 0 and (e := d // (k * k)) % 4 < 2:
                choices.append(price[e] + base.get(k, Q(k, 3)))
        price[d] = max(choices)
    assert 5**2 * 2705 > 256**2

    checked = 0
    low = Q("10.17")
    print("threshold, all, except 1 4 16 64")
    for b in map(Q, ("12", "16", "22", "26", "27.2", "27.6", "27.7", "28.96")):
        H = {d: Q(t, 1000) for d, t in suggest(int(1000 * b))[0].items()}
        assert sorted(H) == keys
        for d in keys[::-1]:
            checked += 1
            h = H[d]
            assert h > 0
            k = 1
            while k * k * d < 256:
                k += 1
            if d in [8, 12, 17]:
                k = {8: 8, 12: 6, 17: 5}[d]
            elif 29 <= d <= 40:
                k = 4
            elif 65 <= d <= 87:
                k = 3
            if h >= b or d * h * h >= 256**2 or d * (k * h) ** 2 >= 512**2:
                continue
            Y = m - b - price[d]
            assert Y >= 0
            if d * h * h >= 192**2:
                continue
            M = max(H.get(d * i * i, 5) for i in range(2, 54))
            assert M < h
            v = max(Q(2, 3), M / h)
            f = 1 / (v * (1 - v))
            i, j = 0, 256000
            while j - i > 1:
                u = (i + j) // 2
                if u * u * d < 256000**2:
                    i = u
                else:
                    j = u
            C = Q(j, 1000)
            assert C * C * d >= 256**2 and C >= h
            w = f * (C / h - 1)
            assert h * Y - 5 - w >= 0 and (h * Y - 5 - w) ** 2 >= 16 * w
        other = max(v for d, v in H.items() if d not in (1, 4, 16, 64))
        print(b, max(H.values()), other)
        if b < Q("28.96"):
            assert max(H.values()) < low
            low = b
        else:
            assert low == a and other <= c
    assert checked == 10816
    print(checked, "bounds checked")


def last():
    assert 14 + 2 * (a - 2 - 14) > 28
    assert a - c > 2
    # Order two exception bounds
    for i in range(2770, 2896):
        l, u = Q(i, 100), Q(i + 1, 100)
        r = 7 if l < 28 else 4
        f = Q(3, 2) + max(u / 8, l / (3 * (l - c)))
        assert f > Q(9, 2) and f < l / 4
        V = f * (256 / l - 1) + 4 * r / (l - c) * (2 * c / l - 1) ** 2 * (u / 4 + l / (l - 4) - f)
        z = u * (m - u) - 4 - V
        assert z > 0 and z * z > 16 * V, (i, z * z - 16 * V)
    print("126 binary estimates checked")


if __name__ == "__main__":
    start()
    initial()
    descent()
    last()


def denominator():
    # Build the prime powers directly using a sieve.
    prime = bytearray([1]) * 65536
    powers = [1] * 4
    limits = [17000, 127, 1023, 65535]
    for p in range(2, 65536):
        if not prime[p]:
            continue
        for x in range(p * p, 65536, p):
            prime[x] = 0
        for i, n in enumerate(limits):
            q = 1
            while q * p <= n:
                q *= p
            powers[i] *= q
    a, b, d, e = powers
    J = a * (2 * b * d * e) ** 2
    assert (J & -J) == 2**76 and J.bit_length() == 216734
    print("Denominator bits", J.bit_length(), "binary valuation", 76)


if __name__ == "__main__":
    denominator()
