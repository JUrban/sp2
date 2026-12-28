"""Independent check from the other coordinate frame and a sine integral recurrence."""

from collections import Counter
from itertools import product
from flint import arb as A, ctx

ctx.prec = 220
if not __debug__:
    raise RuntimeError("Enable assertions")


def vectors():
    # L1 consists of integral vectors with parity in the Hamming code
    # and their shifts by the all-half vector. Use four times squared length.
    cnt = Counter()
    for b in (0, 1):
        a = Counter({(0, 0, 0): 1})
        for i in range(16):
            q = Counter()
            for j in range(-3, 4):
                z = 2 * j + b
                for (d, e, f), v in a.items():
                    if z * z + d <= 40:
                        q[z * z + d, e ^ (j % 2), f ^ (i if j % 2 else 0)] += v
            a = q
        for (d, e, f), v in a.items():
            if not (e or f):
                assert d % 8 == 0
                cnt[d // 4] += v
    assert cnt.pop(0) == 1
    print("counts", sorted(cnt.items()))
    return cnt


def area(q, s):
    if s >= 4 * q:
        return A(0)
    a = (s / (4 * q)).sqrt()
    b = (1 - a**2).sqrt()
    j = a.acos()
    for k in range(2, 17, 2):
        j = ((k - 1) * j - a * b ** (k - 1)) / k
    # Ratio to whole ball. Twice the sine integral up to pi/2 is pi*C(16,8)/2^16.
    return j * 2**17 / (A.pi() * 12870)


def costs(q):
    r = q.sqrt()
    s = r * 2
    b = (s * s - A(14) / 5) / (2 * s)
    v = (2 * A(34) / 5) * (3 + q) / (6 * (A(19) / 5 - q))
    if b < 2 / A(3).sqrt():
        return min(v, (2 - b) / (2 / A(3).sqrt() - b))
    return v


def rounded(c):
    k = int(round(1000 * float(c)))
    if 1000 * c > k:
        k += 1
    if not ((k - 1) < 1000 * c and 1000 * c <= k):
        # The switch to the exact rational expression when it is on a boundary.
        assert 1000 * c > k - A("1e-50") and 1000 * c < k + A("1e-50")
    return k


def main():
    H = A(249) / 125
    D = A(34) / 5
    assert 2 * H + 2 * (H * (H - 1)).sqrt() < D and 3 * H < D
    sites = vectors()
    y = [A(1992 + 18 * j) / 1000 for j in range(57)]
    k = [rounded(costs(q)) for q in y]
    for j, c in enumerate(k):
        qn = 1992 + 18 * j
        # Exact comparison to both cost alternatives, including every rational tie.
        left = 34000 * (3000 + qn)
        right = 15 * (3800 - qn) * c
        ok1 = left <= right
        q = y[j]
        b = (q - A(7) / 10) / q.sqrt()
        ok2 = (2 * A(3).rsqrt() - b) * c > 1000 * (2 - b)
        assert ok1 or ok2
    assert all(a <= b for a, b in zip(k, k[1:]))
    print("first costs, last", k[0], k[1], k[56])
    assert k[0] == 4533 and k[1] == 4665 and k[56] == 17000
    for i, w in enumerate([-k[1], -k[0] / 2, 0, 500, 1000, 1000]):
        assert 20000 - (1000 + k[1]) * (i - 4) * (i - 5) <= 20 * w
    deficit = 0
    for i, q in enumerate(y[:-1]):
        volume = (A.pi() * q) ** 8 / 40320
        tm = {s: v * area(q, s) * volume for s, v in sites.items()}
        s2 = sum(tm.values()) + volume

        def term(j):
            return (s2 - (2 * j + 1) * volume + 16 * j * (j + 1)) / (j * (j + 1))

        if i == 0:
            reserve = 16 - (1000 + k[1]) * term(4) / 1000
            correction = tm[6] / 4
        else:
            ans = min(term(n) for n in range(1, 151))
            assert ans > 0
            deficit += ans * (k[i + 1] - k[i]) / 1000
    for name, value in [
        ("core", reserve),
        ("second shell", correction),
        ("outer charge", deficit),
        ("difference", reserve - correction - deficit),
    ]:
        print(name, value.str(18))
    assert reserve - correction - deficit > A(59) / 100


if __name__ == "__main__":
    main()
