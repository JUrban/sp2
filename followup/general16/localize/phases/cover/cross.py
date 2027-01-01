"""Independent finite check of the selection lemma in ranks 3, 4 and 5.

Use no relabeling reductions. The manuscript also proves these ranks by hand.
Run without -O. In ranks 3 and 4 insist on a solution outside the span.
"""

from itertools import combinations
from collections import Counter


def parity(u):
    return u.bit_count() & 1


def check(r):
    n = 2**r
    axes = tuple(1 << i for i in range(r))
    frame = (0,) + axes
    labels = set(range(n)).difference(frame)
    extra = list(combinations(sorted(labels), 7 - r - 1))
    lin = [sum(parity(x & a) << x for x in range(n)) for a in range(n)]
    products = [lin[a] & lin[b] for a, b in combinations(axes, 2)]
    forms = [0]
    for term in products:
        forms += [p ^ term for p in forms]
    histogram = Counter()
    for b in forms:
        # b is a normalized quadratic vanishing on a basis.
        totals = [n - 2 * (b ^ l).bit_count() for l in lin]
        if max(map(abs, totals)) > 16:
            continue
        masks = [(7, 0, 0)] + [(0, n - 1, 1)] + [(i + 1, 1 << i, 0) for i in range(r)]
        # For an extra label the unique extrapolation from the basis
        # assigns zero to the entire frame.
        masks.extend((j, 0, 0) for j in range(len(frame), 7))
        for more in extra:
            T = frame + more
            compatible = []
            for j, d, c in masks:
                f = b ^ lin[d] ^ (c * ((1 << n) - 1))
                if any((f >> x) & 1 != (i == j) for i, x in enumerate(T)):
                    continue
                total = 8 * (16 + (-1) ** c * totals[d])
                assert total % n == 0
                total //= n
                assert total > 0
                forbidden = (
                    set(range(n))
                    if r <= 4
                    else {
                        T[j] ^ x ^ y for x, y in combinations(T, 2) if j != 7 and T[j] not in (x, y)
                    }
                )
                compatible.append((j, f, total, forbidden))
            assert compatible
            for l in lin:
                q = b ^ l
                # q restricted to the frame determines each translation.
                internal = {}
                for z in range(n):
                    f = sum(((q >> (x ^ z)) & 1) << x for x in frame)
                    internal.setdefault(f, set()).add(z)
                best = 0
                for j, f, total, forbidden in compatible:
                    f0 = sum(((f >> x) & 1) << x for x in frame)
                    zs = internal.get(f0, set())
                    assert len(zs) <= total
                    safe = total if j == 7 else total - len(zs & forbidden)
                    best = max(best, safe)
                assert best > 0
                histogram[best] += 1
    print(
        "rank",
        r,
        "frames",
        len(extra),
        "cases",
        sum(histogram.values()),
        "best counts",
        dict(sorted(histogram.items())),
    )


if __name__ == "__main__":
    assert __debug__
    for r in range(3, 6):
        check(r)
