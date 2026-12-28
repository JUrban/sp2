"""The remaining squared distance ten. Integer coordinates use units of 1/sqrt(8)."""

from itertools import product, combinations
from functools import reduce
from operator import xor
from pathlib import Path
import json
from frame import dot, data, det

if not __debug__:
    raise RuntimeError("Enable assertions")

I = range(16)
folder = Path(__file__).parent


def shell():
    # b=(v+offset)/sqrt(2) with squared length four
    for i, j in combinations(I, 2):
        for x, y in product((-4, 4), repeat=2):
            a = [0] * 16
            a[i] = x
            a[j] = y
            yield a
    for k in range(1 << 16):
        J = [i for i in I if k >> i & 1]
        if len(J) % 2 or reduce(xor, J, 0):
            continue
        if len(J) == 4:
            for i in set(I) - set(J):
                for signs in product([-2, 2], repeat=5):
                    a = [0] * 16
                    for j, u in zip(J, signs):
                        a[j] = u
                    a[i] = 2 * signs[-1]
                    yield a
        if len(J) == 8:
            for signs in product([-2, 2], repeat=8):
                a = [0] * 16
                for j, u in zip(J, signs):
                    a[j] = u
                yield a
        for i, j in combinations(I, 2):
            a = [1 - 2 * (k >> r & 1) for r in I]
            a[i] *= -3
            a[j] *= -3
            yield a


def candidates(t, U):
    out = set()
    n = m = 0
    for b in shell():
        n += 1
        if dot(t, b) != 0:
            continue
        m += 1
        if any(abs(dot(s, b)) > 8 for s in U):
            continue
        out.add(tuple(x + y for x, y in zip(t, b)))
    print("shell", n, "perpendicular", m, "survivors", len(out))
    assert (n, m, len(out)) == (522720, 161910, 7560)
    return out


def maps(t):
    # A few affine index permutations and compatible sign changes fixing t.
    for f in (lambda j: (j >> 1) + 4 * (j % 2), lambda j: j ^ ((j & 1) << 1), lambda j: j):
        for d in (0, 1):
            P = [2 * (f(i >> 1) ^ (d if i % 2 == 0 else 0)) + i % 2 for i in I]
            assert sorted(P) == list(I)
            assert all(P[i ^ j] == P[i] ^ P[j] ^ P[0] for i in I for j in I)
            A = {i for i in I if t[i] != t[P[i]]}
            for h in range(128):
                B = A | {2 * j + 3 for j in range(7) if h >> j & 1}
                if len(B) % 2 or reduce(xor, B, 0):
                    continue
                s = [-1 if i in B else 1 for i in I]
                assert tuple(a * t[j] for a, j in zip(s, P)) == t
                yield list(zip(s, P))
                if d or any(i != P[i] for i in I):
                    break


def orbits(t, Y):
    G = list(maps(t))
    remaining = Y.copy()
    while remaining:
        x = min(remaining)
        A = {x}
        todo = [x]
        while todo:
            u = todo.pop()
            for g in G:
                v = tuple(a * u[b] for a, b in g)
                if v not in A:
                    A.add(v)
                    todo.append(v)
        assert A <= remaining
        remaining -= A
        yield x, len(A)


def vectors(S, T, d):
    for x in S + T:
        v = tuple(a - b for a, b in zip(x, d))
        if dot(v, v) in (32, 48):
            yield v


def check():
    S, T, t, U = data()
    Y = candidates(t, U)
    W = json.loads((folder / "ten.json").read_text())
    count = 0
    for d, n in orbits(t, Y):
        w = W[count]
        assert list(d) == w[0]
        M = list(vectors(S, T, d))
        B = [M[j] for j in w[1]]
        assert len(B) == 16
        signed = det(B)
        assert abs(signed) == 8 * 8**8
        print("orbit", count, "size", n, "shared sites", len(M), "determinant", signed // 8**8)
        count += 1
    assert count == len(W)
    print("All checks passed.")


if __name__ == "__main__":
    check()
