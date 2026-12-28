"""Integer kernels for pairs of signed subsets. See the accompanying proof."""

from math import comb, perm, prod
from itertools import product
from functools import lru_cache
from collections import defaultdict
from patterns import sizes, cells

diag = [(i, i, x, 0, 0, 0, 0) for i, x in enumerate(sizes)]


@lru_cache(None)
def Q(n, r, a, b, k):
    # Ordered slots, with unordered disjoint pairs in the slots.
    return sum(
        (-1) ** (r - j)
        * comb(r, j)
        * perm(k, j)
        * perm(n - a - b + k, j)
        * perm(a - k, r - j)
        * perm(b - k, r - j)
        for j in range(r + 1)
    )


@lru_cache(None)
def signed(n, d, j):
    return sum((-1) ** h * comb(d, h) * comb(n - d, j - h) for h in range(j + 1))


def kernel(i, j, k, *d):
    """Expand w.r.t. the weights at each ordered pair of labels."""
    u, v = sizes[i], sizes[j]
    n = cells(i, j, k)
    out = defaultdict(int)
    for count in product(*(range(1 + x) for x in n)):
        f = prod(signed(x, y, z) for x, y, z in zip(n, d, count))
        if f == 0:
            continue
        m = sum(count)
        a, b = count[0] + count[1], count[0] + count[2]
        for r in range(1 + min(a, b, m - a, m - b)):
            q = Q(m, r, a, b, count[0])
            if not q:
                continue
            for s in range(1 + min(u - a, v - b, 15 - m - u + a, 15 - m - v + b)):
                w = Q(15 - m, s, u - a, v - b, k - count[0])
                if w:
                    out[(m, r, s), (i, a), (j, b)] += f * q * w
    return dict(out)


def labels():
    slots = defaultdict(list)
    for row in diag:
        for (h, a, b), x in kernel(*row).items():
            assert a == b and x > 0 and a not in slots[h]
            slots[h].append(a)
    return {h: sorted(z) for h, z in sorted(slots.items())}
