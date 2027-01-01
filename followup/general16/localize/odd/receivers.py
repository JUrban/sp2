"""Count all two-shell probes for pairs at squared distances 5 and 7.

Use doubled coordinates for G = D16 + affine/2. For each shape, affine
permutations reduce to one unsigned representative. Sign reductions use
all masks preserving the grid by parity against the affine functions.
"""

from itertools import product, combinations
from functools import reduce
from operator import xor
from math import comb
import numpy as np


def shells():
    eye = np.eye(16, dtype=np.int16) * 2
    roots = [
        a * eye[i] + b * eye[j]
        for i, j in combinations(range(16), 2)
        for a, b in product([1, -1], repeat=2)
    ]
    outer = []
    for f in range(1, 16):
        for c in [0, 1]:
            H = [i for i in range(16) if (f & i).bit_count() % 2 == c]
            for signs in product([-1, 1], repeat=8):
                r = np.zeros(16, dtype=np.int16)
                r[H] = signs
                if signs.count(-1) % 2:
                    for i in set(range(16)) - set(H):
                        outer.extend([r + eye[i], r - eye[i]])
                else:
                    roots.append(r)
    A = np.array(roots)
    B = np.array(outer)
    assert A.shape == (4320, 16) and B.shape == (61440, 16)
    return A, B


def reps(n):
    # m negative signs on H has parity t = (#triples + sum of outside magnitudes) mod 2.
    for j in range(3):
        for nz in ([1], [1] * 3, [1] * 5, [2, 1]):
            if 2 + 2 * j + sum(x * x for x in nz) != n:
                continue
            base = [3] * j + [1] * (8 - j) + [2 * x for x in nz]
            length = len(base)
            flips = set()
            for a in range(65536):
                if a.bit_count() % 2:
                    continue
                if reduce(xor, (i for i in range(16) if (a >> i) & 1), 0) == 0:
                    flips.add(a % (1 << length))
            masks = {
                m for m in range(1 << length) if ((m & 255).bit_count() + j + sum(nz)) % 2 == 0
            }
            while masks:
                a = min(masks)
                orbit = {a ^ x for x in flips}
                assert orbit <= masks
                masks -= orbit
                v = np.array(
                    [(-1 if (a >> i) & 1 else 1) * x for i, x in enumerate(base)]
                    + [0] * (16 - length),
                    dtype=np.int16,
                )
                assert v @ v == 4 * n and sum(v) % 4 == 0
                copies = (
                    30 * comb(8, j) * comb(8, len(nz)) * (2 if nz == [2, 1] else 1) * len(orbit)
                )
                yield j, nz, a, copies, v


def run():
    assert __debug__
    A, B = shells()
    for n in [5, 7]:
        total = 0
        for j, nz, a, copies, v in reps(n):
            total += copies
            count = [
                int(np.count_nonzero(D @ v == 2 * (n + s - t)))
                for D, s, t in [(A, 2, 2), (A, 2, 3), (B, 3, 2), (B, 3, 3)]
            ]
            assert count == {5: [2, 35, 35, 336], 7: [0, 1, 1, 32]}[n]
            print(n, j, nz, a, copies, count)
        print("total shell", n, total)


if __name__ == "__main__":
    run()
