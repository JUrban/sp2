"""Frame periods from sharp short-shell counts. Generate midpoint rank jobs."""

from collections import Counter
from itertools import combinations
import sys

sys.path.insert(0, "../joint")
from eight import Q, beta, exchange, hit, placement

if not __debug__:
    raise RuntimeError("Enable assertions")


def forced(T, t):
    # For z=t+s require all labels even to t to be even to z as well.
    E = [x for x in T if not Q[t ^ x]]
    for s in range(1, 256):
        z = t ^ s
        if any(Q[z ^ x] for x in E):
            continue
        O = [x for x in T if Q[z ^ x]]
        # An exceptional family requires four independent, pairwise
        # orthogonal labels among the inner points, relative to z.
        for A in combinations(E, 4):
            if any(Q[x ^ y] for x, y in combinations(A, 2)):
                continue
            L = {0}
            for x in A:
                L |= {i ^ x ^ z for i in L}
            if len(L) == 16 and len({x >> 4 for x in L}) in (2, 8):
                if sum(all(Q[x ^ h] for h in O) for x in A) < 3:
                    break
        else:
            yield s


def jobs(T):
    F = {t: set(forced(T, t)) for t in T}
    U = [t for t in T if not F[t]]
    assert len(U) <= 2
    # A character nontrivial on twice Barnes-Wall can only occur
    # on phases with mutually polar-orthogonal forced frames.
    L = [
        (t, R)
        for t, R in F.items()
        if R and not any(beta(r, s) for r, s in combinations(R, 2))
    ]
    # If only unforced phases occur, an even pair supplies a frame.
    # An odd pair is impossible by generation from the outer shell.
    if len(U) == 2 and not Q[U[0] ^ U[1]]:
        L.append((None, {U[0] ^ U[1]}))
    S = set(hit(L))
    assert all(S & R for t, R in L)
    return len(U), {placement(T, s) for s in S}


if __name__ == "__main__":
    J = set()
    C = Counter()
    for line in open("../joint/open8"):
        T = list(map(int, line.split()))
        for V in [T, list(map(exchange, T))]:
            n, A = jobs(V)
            C[n, bool(A)] += 1
            J |= A
    print("unforced, need spectra, cases", sorted(C.items()))
    print("jobs", len(J), sorted(Counter(s for s, A in J).items()))
    with open(sys.argv[1], "w") as f:
        for s, A in sorted(J):
            print(s, *A, file=f)
