"""Check the mixed coordinate-parity certificates exactly."""
from functools import lru_cache
import json
from math import comb
from pathlib import Path


@lru_cache(None)
def K(n, p, i):
    return sum((-1)**s*comb(i, s)*comb(n-i, p-s) for s in range(p+1))


def intersection(k, j, a, b):
    """Centers at radius a and b from two fixed words differing in j places."""
    if (a+b+j) % 2:
        return 0
    d, e = (a-b+j)//2, (a+b-j)//2
    return comb(j, d)*comb(k-j, e) if d >= 0 and e >= 0 else 0


def mixed_cut(t, hi, weights):
    k = 28-t
    if t == 20:
        # Ordinary length-20 LP bound inside every label.
        for i in [0]+list(range(8, 21, 2)):
            f = sum(c*K(20, j, i) for j, c in enumerate([185, 147, 64, 21, 3]))
            assert f < 291*185 if i == 0 else f <= 0
        maximum = max(2*(290*i)*(290*(7-i)) for i in range(8))
        assert len(weights) == 2 and all(len(w) == 1 for w in weights)
        unit = 1000
        values = []
        for (x,) in weights:
            assert type(x) is int
            const = 512*unit**2-16*unit*x
            values.append([maximum*(const+x*x*v) for v in [8, 1]+[0]*7])
        values.append([-2*hi*(32768-hi)*unit**2*6*(j == 3) for j in range(9)])
        return values, maximum*unit**2
    assert t in (8, 16)
    r = (32-t)//8

    def cap(n):
        return 2*comb(n, 2)//3 if t == 8 else 32*comb(n, 2)

    maximum = max(2*cap(n)*cap(k-n) for n in range(k+1))
    assert maximum == (1800 if t == 8 else 460800)
    assert len(weights) == 2 and all(len(w) == r for w in weights)
    assert all(type(z) is int for w in weights for z in w)
    unit = 1000
    scale = maximum*unit**2
    values = []
    for w in weights:
        constant = (2**(k-1)*unit**2 - 2*unit*sum(comb(k, a)*x for a, x in enumerate(w)))
        values.append([maximum*(constant +
                       sum(x*y*intersection(k, j, a, b)
                           for a, x in enumerate(w) for b, y in enumerate(w)))
                       for j in range(k+1)])
    values.append([-2*hi*(32768-hi)*unit**2*intersection(k, j, r, r)
                   for j in range(k+1)])
    return values, scale


def prove(t, data, hi=0, extra=None):
    k = 28 - t
    for p, q, x, y, z in data:
        assert all(type(u) is int for u in [p, q, x, y, z])
        assert 0 <= p <= t and 0 <= q <= k
        assert x >= 0 and y >= 0 and x*y >= z*z
        assert p == 0 or z == 0

    def term(p, q, i, j):
        return K(t, p, i)*K(k, q, j)

    empty, scale = [[0]*(k+1)]*3, 1
    if extra:
        coefficient, weights = extra
        assert type(coefficient) is int and coefficient >= 0
        empty, scale = mixed_cut(t, hi, weights)
        empty = [[coefficient*y for y in row] for row in empty]

    def within(b, i, j):
        return empty[b][j] + scale*sum(row[2+b]*term(*row[:2], i, j) for row in data)

    cross = max(empty[2][j] + scale*sum(2*z*K(k, q, j) for p, q, x, y, z in data)
                for j in range(k+1) if t+4*j >= 32)
    gap = []
    for b in [0, 1]:
        off = max(within(b, i, j) for i in range(t+1) for j in range(k+1)
                  if i+j >= 8 and (i+j) % 2 == 0)
        cross += off
        gap.append(within(b, 0, 0)-off)
        assert gap[-1] >= 0
    return lambda u: cross*u*(32768-u) + gap[0]*(32768-u) + gap[1]*u < 0


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    cert = json.loads(Path(__file__).with_name("split.json").read_text())
    for t in (8, 12, 16, 20):
        lo = 16384
        for hi, data, *rest in cert[str(t)]:
            assert lo <= hi <= 32206
            valid = prove(t, data, hi, *rest)
            assert valid(lo) and valid(hi)
            lo = hi+1
        assert lo == 32207
        print("Verified", len(cert[str(t)]), "stock-size intervals at t =", t)


if __name__ == "__main__":
    main()
