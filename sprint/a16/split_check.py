"""Check the mixed coordinate-parity certificates exactly."""
from functools import lru_cache
import json
from math import comb
from pathlib import Path


@lru_cache(None)
def K(n, p, i):
    return sum((-1)**s*comb(i, s)*comb(n-i, p-s) for s in range(p+1))


def prove(t, data):
    k = 28 - t
    for p, q, x, y, z in data:
        assert all(type(u) is int for u in [p, q, x, y, z])
        assert (p == -1 and t == 20 and q == 0) or (0 <= p <= t and 0 <= q <= k)
        assert x >= 0 and y >= 0 and x*y >= z*z
        assert p == 0 or z == 0

    def term(p, q, i, j):
        if p == -1:
            return 256*(i+j == 0) - (j == 0)
        return K(t, p, i)*K(k, q, j)

    def within(b, i, j):
        return sum(row[2+b]*term(*row[:2], i, j) for row in data)

    cross = max(sum(2*z*K(k, q, j) for p, q, x, y, z in data)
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
    for t in (9, 12, 17, 20):
        lo = 16384
        for hi, data in cert[str(t)]:
            assert lo <= hi <= 32206
            valid = prove(t, data)
            assert valid(lo) and valid(hi)
            lo = hi+1
        assert lo == 32207
        print("Verified", len(cert[str(t)]), "stock-size intervals at t =", t)


if __name__ == "__main__":
    main()
