"""Sharp certificate, independent direct box and Hessian verification.

Use complete unsorted cubes and clip only with the indicated linear constraints.
"""

from cross import calculate, tensor, split, ok, positive, QQ, X, Y, Z
from itertools import product
from pathlib import Path
import numpy as np
from sympy import Matrix
import sys, json

den = 2**52
radius = 2**15


def local(p, v):
    # v has entries 0,1. The expansion point is v/2.
    n = len(v)
    u = p.compose({a: a + QQ(b, 2) for a, b in zip((X, Y, Z), v)})
    ok(min(sum(i) for i in u) == 2 and all(not sum(i[n:]) for i in u))
    h = [[QQ(0)] * n for i in range(n)]
    delta = QQ(0)
    for i, c in u.items():
        d = sum(i)
        if d == 2:
            a, b = [j for j, t in enumerate(i) for _ in range(t)]
            h[a][b] += c
            h[b][a] += c
        else:
            # Bound the sum of absolute changes in all Hessian entries.
            delta += d * (d - 1) * abs(c) / radius ** (d - 2)
    positive(h)
    ok(Matrix(h).inv().trace() * delta < 1, "Hessian variation", v)
    return tuple(i * (den // 2) for i in v)


def verify(p, domain):
    n = (3, 3, 2, 1)[domain]
    limit = (3, 2, 1, 1)[domain] * den
    pts = [
        v
        for v in product([0, 1], repeat=n)
        if n == 3 or (n == 2 and sum(v) <= 1) or (n == 1 and v[0] == 1)
    ]
    centers = [local(p, q) for q in pts]
    b = tensor(p)
    ok(b.ndim == n)
    print("Domain", domain, "degrees + 1", b.shape, "local centers", len(centers), flush=True)
    stats = [0, 0, 0]
    depth = 0
    stack = [(b, (0,) * n, (den,) * n, 0)]
    while stack:
        b, lo, hi, k = stack.pop()
        depth = max(k, depth)
        if sum(lo) > limit:
            stats[0] += 1
            continue
        if b.min() > 0:
            stats[1] += 1
            continue
        if any(
            all(m - den // radius <= u <= w <= m + den // radius for m, u, w in zip(x, lo, hi))
            for x in centers
        ):
            stats[2] += 1
            continue
        ok(k <= 135 and sum(stats) < 100000, "subdivision limit", lo, hi, stats)
        # Near a cut, halve a longest edge. Else use largest second difference.
        if sum(hi) > limit:
            i = max(range(n), key=lambda j: hi[j] - lo[j])
        else:
            i = max(range(n), key=lambda j: int(np.max(abs(np.diff(b, n=2, axis=j)))))
        ok((lo[i] + hi[i]) % 2 == 0, "non-integral midpoint")
        m = (lo[i] + hi[i]) // 2
        a, c = split(b, i)
        stack.append((a, lo, hi[:i] + (m,) + hi[i + 1 :], k + 1))
        stack.append((c, lo[:i] + (m,) + lo[i + 1 :], hi, k + 1))
    print("Clipped, positive, local pieces", stats, "depth", depth, flush=True)


def main(path):
    for i, p in enumerate(calculate(json.loads(path.read_text()), 2160)):
        verify(p, i)
    print("Independent sharp test PASS")


if __name__ == "__main__":
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name("equality.json"))
