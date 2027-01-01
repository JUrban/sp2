"""Replay all determinant and root bounds. Only the proposed mass caps are imported."""

from fractions import Fraction as Q
import runpy
import sys

if not __debug__:
    sys.exit("Run with assertions enabled")


def audit():
    # Use the computed numbers as an untrusted table of suggestions.
    suggest = runpy.run_path("descent.py")["table"]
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

    # Every additional lattice has capacity below five.
    assert 5**2 * 2705 > 256**2

    checked = 0
    low = Q("10.25")
    for a in map(Q, ("12", "16", "22", "26", "27.2", "27.7", "27.9", "27.96", "28.96")):
        H = {d: Q(t, 1000) for d, t in suggest(int(1000 * a))[0].items()}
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
            if h >= a or d * h * h >= 256**2 or d * (k * h) ** 2 >= 512**2:
                continue
            Y = Q("31.96") - a - price[d]
            assert Y >= 0
            if d * h * h >= 192**2:
                continue
            M = max(H.get(d * i * i, 5) for i in range(2, 54))
            assert M < h
            v = max(Q(2, 3), M / h)
            f = 1 / (v * (1 - v))
            # Independently find an upper capacity by a binary search.
            i, j = 0, 256000
            while j - i > 1:
                b = (i + j) // 2
                if b * b * d < 256000**2:
                    i = b
                else:
                    j = b
            C = Q(j, 1000)
            assert C * C * d >= 256**2 and C >= h
            w = f * (C / h - 1)
            assert h * Y - 5 - w >= 0 and (h * Y - 5 - w) ** 2 >= 16 * w
        if a < Q("28.96"):
            assert max(H.values()) < low
            low = a
        else:
            assert low == Q("27.96")
            assert max(v for d, v in H.items() if d not in (1, 4, 16)) <= Q("25.6")
    assert checked == 12168
    print(checked, "determinant caps verified")


def components():
    # Enumerate unordered root systems including incomplete ones.
    for det, eps in [(4, Q(1, 10)), (16, Q(1, 5))]:
        ADE = [(f"A{n}", n, n * (n + 1), Q(1, n + 1)) for n in range(1, 17)]
        ADE += [(f"D{n}", n, 2 * n * (n - 1), Q(1, n)) for n in range(4, 17)]
        ADE += [("E6", 6, 72, Q(10, 82)), ("E7", 7, 126, Q(1, 10)), ("E8", 8, 240, Q(1, 16))]

        def extend(i, root, rank, names):
            if det * (32 + root) ** 2 > 255 * 32**2:
                yield names
            for j in range(i, len(ADE)):
                s, n, r, frac = ADE[j]
                if n + rank <= 16 and frac > eps:
                    yield from extend(j, root + r, rank + n, (*names, s))

        allowed = set(extend(0, 0, 0, ()))
        print("D", det, "root systems", sorted(allowed))
        if det == 4:
            assert allowed == {("D8", "D8"), ("D7", "D9")}
        else:
            assert allowed == {("D4",) * 4}


if __name__ == "__main__":
    audit()
    components()
