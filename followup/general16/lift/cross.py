"""Independent short-vector count using two eight-dimensional projections."""

import re
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np

text = Path(__file__).with_name("lift.tex").read_text()
signs = text.split(r"C=\begin{pmatrix}")[-1].split(r"\end{pmatrix}")[0]
C = np.array([1 if x == "+" else -1 for x in re.findall(r"[+-]", signs)]).reshape(8, 8)
A = np.block([[2 * np.eye(8, dtype=int), C], [C.T, np.zeros((8, 8), dtype=int)]])
assert np.array_equal(A @ A - 2 * A, 8 * np.eye(16, dtype=int))
assert np.trace(A) == 16


def grow(z, d, pattern, tally):
    if len(z) == 8:
        tally[(d, sum(z) % 4)].append(z)
        return
    for v in range(-3, 4):
        if v % 2 == pattern[len(z)] and d + v**2 <= 12:
            grow(z + [v], d + v**2, pattern, tally)


# Evaluate all affine words by linear combinations of truth tables.
basis = [np.ones(16, dtype=int)] + [(np.arange(16) // 2**j) % 2 for j in range(4)]
blocks = {}
for mask in range(32):
    bits = np.zeros(16, dtype=int)
    for k, row in enumerate(basis):
        if (mask >> k) & 1:
            bits ^= row
    left, right = tuple(bits[::2]), tuple(bits[1::2])
    for pattern in (left, right):
        if pattern not in blocks:
            b = defaultdict(list)
            grow([], 0, pattern, b)
            blocks[pattern] = b
assert len(blocks) == 16

counts = Counter()
for u, ub in blocks.items():
    # The odd-index restriction is either the even one or its complement.
    for v in (u, tuple(1 - w for w in u)):
        for (r, pr), lhs in ub.items():
            for (s, ps), rhs in blocks[v].items():
                if r + s == 0 or r + s > 12 or (pr + ps) % 4:
                    continue
                W = np.c_[np.repeat(lhs, len(rhs), axis=0), np.tile(rhs, (len(lhs), 1))]
                values = np.einsum("ni,ij,nj->n", W, A, W)
                for q, k in zip(*np.unique(values, return_counts=True)):
                    counts[(r + s, int(q))] += int(k)

print("squared lengths doubled and derivative times 32")
for pair, n in sorted(counts.items()):
    print(*map(int, pair), n)
assert counts == {
    (8, 0): 2160,
    (8, 16): 2160,
    (12, -24): 240,
    (12, -8): 8640,
    (12, 8): 30240,
    (12, 24): 20160,
    (12, 40): 2160,
}
print("PASS")
