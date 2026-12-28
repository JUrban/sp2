"""Enumerate the contacts lost by the planar example, and by the three-axis variant."""

from collections import Counter
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Enable assertions")

sys.path.insert(0, str(Path(__file__).parent.parent))
from coords import inner

# In the first frame use integer numerators in units of 1/sqrt(2).
# The replacement is at 2e_0, with periods 4 or 12 by coordinate.


def check(k, S):
    mod = [4] * k + [12] * (16 - k)
    P = (2,) + (0,) * 15
    H = set()
    for i in range(16):
        for s in (-2, 2):
            h = list(P)
            h[i] = (h[i] + s) % mod[i]
            H.add(tuple(h))
    assert len(H) == 32 - k
    incidences = Counter()
    for h in H:
        for v in S:
            x = tuple((a + b) % c for a, b, c in zip(h, v, mod))
            if x not in H:
                incidences[x] += 1
    print("short periods", k, "vacancies", len(H), "affected lattice sites", len(incidences))
    print("contact deficits", sorted(Counter(incidences.values()).items()))
    if k == 2:
        assert max(incidences.values()) == 8
    if k == 3:
        assert max(incidences.values()) > 8


if __name__ == "__main__":
    S = [tuple(x // 2 for x in s) for s in inner()[0]]
    assert len(set(S)) == 4320
    for k in (0, 1, 2, 3):
        check(k, S)
