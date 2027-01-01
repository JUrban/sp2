"""Generate normalized problems for occupied pairs at squared separation five."""

import sys
from itertools import combinations
from functools import reduce
from operator import xor

sys.path.insert(0, "../joint")
from eight import orbit, M, exchange, Q

if not __debug__:
    raise RuntimeError()


def build():
    # Keep the order of the two opposite frame labels, 1 and 16.
    A = {}
    pairs = set()
    # Orbit helper sorts the vertices, so implement ordered BFS.
    origin = (1, 16)
    A[origin] = list(range(256))
    pending = [origin]
    for e in pending:
        for a in M:
            v = (a[e[0]], a[e[1]])
            if v not in A:
                A[v] = [A[e][a[i]] for i in range(256)]
                pending.append(v)
    bydiff = {i: [] for i in range(256) if Q[i]}
    for (r, s), a in A.items():
        assert not Q[r] and not Q[s] and Q[r ^ s]
        assert (a[r], a[s]) == origin
        bydiff[r ^ s].append((r, a))
    assert len(A) == 8640 and all(len(x) == 72 for x in bydiff.values())
    return bydiff


def cases(T):
    for x, y in combinations(T, 2):
        if not Q[x ^ y]:
            continue
        for r, a in A[x ^ y]:
            yield tuple(sorted(a[t ^ x ^ r] for t in T))


if __name__ == "__main__":
    A = build()
    for i, line in enumerate(open("../joint/open8")):
        T = list(map(int, line.split()))
        for j, U in enumerate((T, list(map(exchange, T)))):
            for C in sorted(set(cases(U))):
                print(i, j, *C)
