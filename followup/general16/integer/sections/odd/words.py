"""Verify the binary form of the construction. All distances in the loop are doubled-coordinate squares."""

from collections import Counter
from itertools import combinations
from pathlib import Path

words = [int(x, 16) for x in Path(__file__).with_name("binary144.txt").read_text().split()]
assert len(words) == len(set(words)) == 144
assert all(0 <= x < 4096 and x.bit_count() % 2 == 0 for x in words)
dist = Counter((x ^ y).bit_count() for x, y in combinations(words, 2))
assert min(dist) == 4
print("Hamming", sorted(dist.items()))
# For each word take both copies and find the weighted number of deletions.
a = (3, 3, 1, 3, 2, 0, 2, 0)
loss = Counter()
for word in words:
    for s in (0, 1):
        dist2 = [((2 * (word >> j & 1) + s - a[j] + 2) % 4 - 2) ** 2 for j in range(8)]
        r = sum(dist2)
        assert r % 4 == 0
        if r < 12:
            loss[r // 4] += 1 + (dist2[1] == 4)
print("deletion", sorted(loss.items()))
assert sum(loss.values()) == 90
assert 16 + 3 * 288 - 90 == 790 > 768
# Identify the two presentations. In each block use H diag(-1,1,1,1)/2.
codes = list(map(int, Path(__file__).with_name("code144.txt").read_text().split()))
encoded = []
for v in codes:
    x, k = divmod(v, 8)
    if x.bit_count() % 2:
        w = 15 ^ (1 << (k % 4))
    else:
        w = sum((((j & k & 3).bit_count() ^ (k % 4 == 0)) & 1) << j for j in range(4))
    if k >= 4:
        w ^= 15
    encoded.append(x + 256 * w)
assert sorted(encoded) == words
print("presentations agree")
