"""An exact two-orbit separation and witnesses for all remaining orbits."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from closure import *

short_pattern = (-1, -1, 4, -4, -4, 2)
angle_pattern = (-1, -1, 4, -4, -2, 4)


def contrast():
    a, b, c, d = [tuple(int(i == j) for i in range(4)) for j in range(4)]
    B = 8
    for t in (short_pattern, angle_pattern):
        G = matrix(t, B)
        zero = (0,) * 4
        P = {zero, a, b, c, d}

        def force(u, v):
            assert u in P and v in P and dot(G, sub(u, v), sub(u, v)) == B
            z = add(u, sub(u, v))
            P.add(z)
            return z

        if t == short_pattern:
            x = force(b, c)
            y = force(force(zero, d), a)
            assert dot(G, sub(x, y), sub(x, y)) == 6
            print("collision", t, x, y)
        else:
            x = force(c, b)
            y = force(x, force(c, zero))
            z = force(d, force(zero, a))
            assert dot(G, sub(z, y), sub(z, y)) == B
            assert dot(G, sub(x, y), sub(x, y)) == B
            assert dot(G, sub(x, y), sub(z, y)) == 3
            print("product 3/8", t, x, y, z)


def realizes(T, B, law):
    A = matrix(T, B)
    S = short(A, B)
    zero = (0,) * 4
    full = True
    count = 0
    for i in (0, 1, 2, 4, 8):
        C = []
        for v, h in S:
            if v < zero or (i ^ odd(v)).bit_count() > 1:
                continue
            if h < B:
                full = False
                break
            C.append(v)
        count = max(count, len(C))
        for k in (2, 3, 4):
            for U in combinations(C, k):
                w = tuple(dot(A, U[i], U[j]) for i in range(k) for j in range(i))
                if w not in law[k]:
                    full = False
    if full:
        return "full", count
    bad, extra = forced(A, B, S)
    assert not bad and not extra, (T, bad, extra)
    print("clique construction", T)
    return "clique", 4


def run(tab):
    V = [tuple(u[:6]) for u in tab["entries"]]
    assert len(V) == len(set(V)) and tab["den"] == 8
    T = [u for u in V if u not in (short_pattern, angle_pattern)]
    law = support(T, 8)
    assert short_pattern not in law[4] and angle_pattern not in law[4]
    print("input", len(V), "tested", len(T))
    print("types", [(k, len(v)) for k, v in sorted(law.items())])
    assert (3,) not in law[2]
    cases = Counter(realizes(v, 8, law) for v in T)
    print("realizations by kind and max number of lines", sorted(cases.items()))
    print("PASS", len(T), "realizable")


if __name__ == "__main__":
    contrast()
    run(json.loads(Path(sys.argv[1]).read_text()))
