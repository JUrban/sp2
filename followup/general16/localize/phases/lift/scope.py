"""Exhaust all subspaces through dimension five, keeping both triality orbits."""

from geometry import planes, incidence, spaces, q, types
from collections import Counter
import math

if not __debug__:
    raise RuntimeError("Enable assertions.")


def mask(row):
    return sum(int(v) << i for i, v in enumerate(row))


def gauss(n, k):
    return math.prod((1 << n) - (1 << j) for j in range(k)) // math.prod(
        (1 << k) - (1 << j) for j in range(k)
    )


def scan():
    bad = incidence()
    print("directions", len(planes), "types", len(types))
    families = [[0] * 256 for _ in range(256)]
    for (x, y, z), row in zip(planes, bad, strict=True):
        families[x][y] = mask(row)
    qv = list(map(q, range(256)))
    rad = [[not (qv[x] ^ qv[y] ^ qv[x ^ y]) for y in range(256)] for x in range(256)]
    for k in range(1, 6):
        result = Counter()
        for B, S in spaces(k):
            T = [x for x in S if x and not qv[x]]
            R = [x for x in S if all(rad[x][y] for y in B)]
            o = 0
            n = 0
            for i, y in enumerate(T):
                f = families[y]
                for x in T[i + 1 :]:
                    b = f[x]
                    if b:
                        n += 1
                        o |= b
            p = len(S) - 1 - len(T)
            result[(len(R), sum(map(qv.__getitem__, R)), p, n, 120 - o.bit_count())] += 1
        assert sum(result.values()) == gauss(8, k)
        print("rank", k, gauss(8, k), "subspaces")
        for a, b in sorted(result.items()):
            print("  radical, odd radical, odd, directions, good, count:", *a, b)
        print("  total admitting a window", sum(v for a, v in result.items() if a[-1]), flush=True)


if __name__ == "__main__":
    scan()
