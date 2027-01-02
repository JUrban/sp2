"""Independent checks for steps.tex, not a proof of the limiting argument."""

from collections import defaultdict
from itertools import combinations
from flint import fmpz_mat


def sig(v):
    # v encodes the physical vector v/2. Reduce modulo the all-half shift
    # then modulo the integral part of Barnes-Wall.
    w = [a - (v[0] & 1) for a in v]
    t = 0
    for i, a in enumerate(w):
        if (a // 2) & 1:
            t ^= i
    return tuple(a & 1 for a in w), sum(a // 2 for a in w) & 1, t


def shell():
    for m in range(1, 16):
        for bit in (0, 1):
            half = [i for i in range(16) if (m & i).bit_count() & 1 == bit]
            assert len(half) == 8
            for mask in range(256):
                if mask.bit_count() & 1:
                    v = [0] * 16
                    for j, i in enumerate(half):
                        v[i] = -1 if mask >> j & 1 else 1
                    for i in range(16):
                        if i not in half:
                            for s in (-2, 2):
                                v[i] = s
                                yield tuple(v)
                            v[i] = 0


def grid():
    classes = defaultdict(set)
    for v in shell():
        assert sum(a * a for a in v) == 12
        classes[sig(v)].add(v)
    assert len(classes) == 120
    for Y in classes.values():
        assert len(Y) == 512
        assert {tuple(-a for a in v) for v in Y} == Y
        y = min(Y)
        mat = [[a - b for a, b in zip(v, y)] for v in sorted(Y)]
        zero = sig([0] * 16)
        assert all(sig(v) == zero for v in mat)
        rows = [r for r in fmpz_mat(mat).hnf().tolist() if any(r)]
        assert len(rows) == 16
        assert abs(fmpz_mat(rows).det()) == 16 * 2**16
    print("Odd classes 120, sites per nearest shell 512, difference covolume 16")


def congruences():
    # If all three indices shared an odd squared difference, slopes from
    # any pair (i,j) would have (i-j)s=0 and (i-k)s=1/2 modulo one.
    count = 0
    for j, k in combinations(range(1, 101), 2):
        bad = []
        for u, v, w in [(0, j, k), (0, k, j), (j, k, 0)]:
            m = v - u
            if all((2 * a * (u - w) - m) % (2 * m) for a in range(m)):
                bad.append((u, v))
        assert bad
        count += 1
    print("Three-row congruence contradictions", count)


if __name__ == "__main__":
    assert __debug__
    congruences()
    grid()
