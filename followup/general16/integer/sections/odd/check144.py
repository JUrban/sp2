"""Independent exact check of a row exceeding the target, with no numerical imports."""

from pathlib import Path
from itertools import combinations
from collections import Counter

code = list(map(int, (Path(__file__).parent / "code144.txt").read_text().split()))
assert len(code) == len(set(code)) == 144 and 0 <= min(code) and max(code) < 2048
# Every coordinate is doubled. This explicit table uses the signed unit axes
# or the rows of a 4 by 4 Walsh matrix on four coordinate positions.
H = [(1, 1, 1, 1), (1, -1, 1, -1), (1, 1, -1, -1), (1, -1, -1, 1)]
U = []
for j in code:
    v, k = divmod(j, 8)
    bit = tuple(int(x) for x in reversed(f"{v:08b}"))
    direction = H[k % 4] if sum(bit) % 2 else tuple(2 * int(i == k % 4) for i in range(4))
    direction = tuple(a if k < 4 else -a for a in direction)
    for h in [0, 1]:
        X = tuple(2 * t + h for t in bit)
        Y = (0,) * (4 * h) + direction + (0,) * (4 - 4 * h)
        assert sum(t * t for t in Y) == 4
        U.append((X, Y))


def norm(X):
    return sum(t * t for t in X)


def near2(X, Y, period):
    return sum(min((p - q) % d, (q - p) % d) ** 2 for p, q, d in zip(X, Y, period))


P = (4,) * 8
q = Counter(
    near2(x, z, P) + norm([a - b for a, b in zip(u, v)]) for (x, u), (z, v) in combinations(U, 2)
)
assert min(q) >= 16 and all(t % 8 == 0 for t in q)
print(
    "rows",
    len(U),
    "target",
    256,
    "all base pairs",
    sum(q.values()),
    sorted((k // 4, v) for k, v in q.items()),
)

# Add a center row. Only the second horizontal period is enlarged.
anchor = (3, 3, 1, 3, 2, 0, 2, 0)


def extend(h):
    p = (4, 4 * h) + (4,) * 6
    removed = Counter()
    keep = []
    for x, v in U:
        for i in range(h):
            y = (x[0], x[1] + 4 * i) + x[2:]
            d = near2(y, anchor, p)
            assert d % 4 == 0
            if d < 12:
                removed[d // 4] += 1
            else:
                keep.append((y, v))
    assert len(keep) == h * 288 - 90
    assert len(set(keep)) == len(keep)
    print(
        "multiple", h, "discard", sorted(removed.items()), "mass", 16 + len(keep), "target", 256 * h
    )
    assert 16 + len(keep) > 256 * h
    if h == 3:
        # Directly check the torus in all sixteen coordinates.
        T = [x + v for x, v in keep] + [anchor + (0,) * 8]
        Q = p + (8,) * 8
        dist = Counter(near2(x, y, Q) for x, y in combinations(T, 2))
        assert min(Q) >= 4 and min(dist) >= 16 and all(t % 4 == 0 for t in dist)
        assert dist[20] and dist[28]
        print(
            "anchored torus",
            len(T),
            "pairs",
            sum(dist.values()),
            sorted((k // 4, v) for k, v in dist.items()),
        )
        return T, Q


for h in (3, 4, 10):
    extend(h)
