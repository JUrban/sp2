"""Quadratic identities giving the fifteen-coordinate sum when no second neighbor is a contact."""

from fractions import Fraction
from math import lcm
import sys
import json
from pathlib import Path

if not __debug__:
    raise RuntimeError("Enable assertions")

folder = Path(__file__).parent
sys.path.insert(0, str(folder.parent / "insert"))
from audit import S, T, maps, sign_change


def check(p, q, m, rows):
    signs = sign_change(p, q)

    def allowed(r):
        if sorted(r) == [0] * 16 + [1]:
            return True
        if (
            sorted(r) == [-1] + [0] * 15 + [1]
            and r.index(1) in (1, 2)
            and r.index(1) < r.index(-1) < 16
        ):
            return True
        if r == [-2] + [0] * 15 + [5]:
            return True
        # The right side in the shell test equals 2a or 2a+1.
        for k in (1, 2):
            v = [-k * x * s for x, s in zip(r, signs)]
            v[0] += 4
            if (r[-1] == 0 and tuple(v) in S) or (k * r[-1] == 2 and tuple(v) in T):
                return True
        return False

    G = list(maps(q))
    coeff = Fraction(m)
    D = lcm(coeff.denominator, *(Fraction(w).denominator for w, a, b in rows))
    M = [[0] * 17 for _ in range(17)]
    for w, a, b in rows:
        n = int(Fraction(w) * D)
        assert n > 0 and len(a) == len(b) == 17 and all(type(t) is int for t in a + b)
        for g in G:
            x = [a[i] for i in g]
            y = [b[i] for i in g]
            assert allowed(x) and allowed(y)
            for i, u in enumerate(x):
                if u:
                    for j, v in enumerate(y):
                        M[min(i, j)][max(i, j)] += n * u * v
    # z=2a+1, Y=sum over positive indices, X=(a,x_1,...,x_15,1).
    # Subtract (z-Y) - m*(|d|^2 - 2z).
    N = D * len(G)
    for i in range(16):
        M[i][i] += int(N * coeff)
        if i > 0:
            M[i][16] += N
    M[0][16] -= 2 * N + 4 * int(N * coeff)
    M[16][16] -= N + 2 * int(N * coeff)
    assert all(not x for r in M for x in r)
    print(p, q, "products", len(rows), "expanded", len(rows) * len(G))


if __name__ == "__main__":
    data = [json.loads(line) for line in (folder / "sums.jsonl").read_text().splitlines()]
    assert [(p, q) for p, q, *_ in data] == [(p, q) for p in (0, 1) for q in range(5)]
    for row in data:
        check(*row)
    print("All identities verified.")
