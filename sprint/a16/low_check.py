"""Exact checks for the mixed parity theorem outside the main split LP."""
import sys
sys.dont_write_bytecode = True
from split_check import K
from fractions import Fraction as F
import json
from pathlib import Path


BAD = (10, 14, 18, 20, 22)


def check_local23():
    for i in [0]+list(range(8, 24, 2)):
        p = 40 + sum(c*K(23, j, i) for j, c in enumerate([0, 40, 19, 9, 3, 1]))
        assert p <= (81920 if i == 0 else -64 if i in BAD else 0)

    # Counts a<=b per residual label. Scale the quadratic inequality by 6400.
    m = 12777  # 8 * 51108/32
    for b in range(1, 2049):
        for a in range(b+1):
            d = a+b
            var = (8*b-m)**2 + (8*a-m)**2*(a > 0)
            upper = (160*d*6400 + 101*var + 640*(b-a)**2
                     - 610*800*(8*d-m*(1+(a > 0))))
            cost = 4000*(a*(2048-a) + (a <= 1024)*b*(2048-b))
            assert cost <= upper


def check31(t, rows):
    k = 28-t
    for p, q, s, w in rows:
        assert all(type(u) is int for u in [p, q, s, w])
        assert w > 0 and 0 <= q <= k
        if p == -1:
            assert t == 23 and q == s == 0
        else:
            assert 0 <= p <= t
            assert s in ((-1, 1) if p == 0 else (0,))

    def entry(i, j):
        total = 0
        for p, q, s, w in rows:
            if p == -1:
                if i == j == 0:
                    total += w*(16111*8-101*12777)
                elif j == 0:
                    total += w*8*((111 if i >= 0 else -10)-100*(i in BAD))
            else:
                total += 800*w*(K(t, p, i) if i >= 0 else s)*K(k, q, j)
        return total

    values = [entry(i, j) for i in range(t+1) for j in range(k+1)
              if i+j >= 8 and (i+j) % 2 == 0]
    values += [entry(-1, j) for j in range(k+1) if t+4*j+8*(j == 0) >= 31]
    assert max(values) < 0 and entry(0, 0)+51107*max(values) < 0
    print("Verified separation squared 31 for t =", t)


def short_codes():
    data = {
        25: ([155, 65, 15, 5, 23, 25, 0, 0, 0, 1],
             [357, 204, 136, 68, 1428, 2856, 1, 1, 1, 2856], 5874),
        26: ([25, 1, 45, 1, 1, 1, 17, 0, 0, 0, 1],
             [42, 3, 256, 12, 28, 84, 5376, 1, 1, 1, 5376], 10435),
        27: ([22, 50, 4, 11, 5, 19, 1, 0, 0, 0, 1],
             [35, 147, 21, 126, 126, 1470, 294, 1, 1, 1, 2205], 18189)
    }
    for n, (nums, dens, limit) in data.items():
        for i in [0]+list(range(8, n+1, 2)):
            value = 1 + sum(F(a, b)*K(n, j, i)
                            for j, (a, b) in enumerate(zip(nums, dens), 1))
            if n == 25:
                value += F(10240, 357)*(30*(i == 0)-30*(i == 24)-(i == 20))
                value += F(20480, 119)*((i == 0)-(i >= 22))
            if i:
                assert value <= 0
            else:
                assert value < limit+1
        cap = {25: 8192, 26: 16384, 27: 24576}[n]

        def bound(k):
            # A forbidden difference halves a space larger than the code bound.
            return min(limit, 2**k if 2**k <= limit else 2**(k-1))

        assert all(bound(k)+bound(n-k) <= cap for k in range(n+1))
        if n == 27:
            assert 2*cap < 51108
            continue
        r = 2**(28-n)
        for mask in range(1, 2**r):
            x = [i for i in range(r) if mask >> i & 1]
            y = [j for j in range(r) if all((i ^ j).bit_count() != 1 for i in x)]
            if y:
                c = len(set(x) & set(y))
                assert (len(x)+len(y)-2*c)*limit + c*cap <= 32768


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    assert 64412*30**14 < 32768*32**14
    assert 51107*31**14 < 32768*32**14 < 51108*31**14
    check_local23()
    table = json.loads(Path(__file__).with_name("low.json").read_text())
    for t in (7, 11, 15, 19, 23):
        check31(t, table[str(t)])
    short_codes()
    print("Verified the short-code certificates and residual supports.")
