"""Three marked lines. Check every cap-axis inequality in their span."""

import sys
from pathlib import Path
from fractions import Fraction
from collections import Counter, defaultdict

sys.path.insert(0, str(Path(__file__).resolve().parent))
from linecheck import read
from conditional import marks

if not __debug__:
    raise RuntimeError("Enable assertions")


def psd(A):
    a, b, c, d, e, f = A
    return (
        min(a, d, f) >= 0
        and a * d >= b * b
        and a * f >= c * c
        and d * f >= e * e
        and a * (d * f - e * e) + 2 * b * c * e >= d * c * c + f * b * b
    )


def conditional(data):
    N, B, t, Q = data
    cases = defaultdict(Counter)
    weights = Counter()
    for (a, b, c, d, e, f), w in Q.items():
        # A signed permutation takes the anchor triple to this sector.
        if a >= b >= abs(c):
            R = a, b, c
            cases[R][max((d, e, f), (-d, -e, -f))] += w
            weights[R] += w
    return cases, weights


def verify_case(T, labels, weight, B, n, debug=False):
    a, b, c = T
    A = ((B, a, b), (a, B, c), (b, c, B))
    det, adj = marks(T, B)
    D = B * det
    assert D > 0 and sum(labels.values()) == weight

    def ip(v, u):
        return sum(x * y * z for x, row in zip(v, adj) for y, z in zip(u, row))

    points = list((v, (n - 3) * w) for v, w in labels.items()) + [(v, weight) for v in A]
    points = [(v, w, 2 * ip(v, v) - D) for v, w in points if 2 * ip(v, v) > D]
    pairs = [(i, j) for i in range(3) for j in range(i, 3)]
    H = tuple(B * A[i][j] for i, j in pairs)
    C = [tuple(w * (h - 2 * v[i] * v[j]) for (i, j), h in zip(pairs, H)) for v, w, s in points]
    edges = []
    for i, (v, w, s) in enumerate(points):
        e = 0
        for j, (u, z, t) in enumerate(points[:i]):
            r = D - 2 * abs(ip(v, u))
            if r < 0 or r * r < s * t:
                e |= 1 << j
        edges.append(e)
    errors = 0
    count = 0

    def visit(P, M, chosen):
        nonlocal errors, count
        count += 1
        if not psd(M):
            if debug and not errors:
                print(
                    "fail",
                    T,
                    [(points[i][0], float(points[i][1] / weight)) for i in chosen],
                    M,
                    flush=True,
                )
            errors += 1
        while P:
            i = P.bit_length() - 1
            P ^= 1 << i
            visit(P & edges[i], tuple(x + y for x, y in zip(M, C[i])), chosen + [i])

    visit((1 << len(points)) - 1, tuple(weight * x for x in H), [])
    return count, errors


def failures(data):
    N, B, t, Q = data
    R = [(d, e, f, w) for (a, b, c, d, e, f), w in Q.items() if a == b == 1 and c == -1]
    w = sum(w for d, e, f, w in R)
    u = sum(w for d, e, f, w in R if d == 4 and f == -4)
    assert B == 8
    for n in (N - 2, N - 1, N):
        y = Fraction(2 * (n - 3) * u, w)
        print("directions", 2 * n, "cap mean", y, "exceeds seven", y > 7, flush=True)
        assert (y > 7) == (n >= 2499)


def check(data, n, debug=False):
    cases, weights = conditional(data)
    tot, bad = 0, 0
    for T, v in sorted(cases.items()):
        s, e = verify_case(T, v, weights[T], data[1], n, debug)
        tot += s
        bad += e
    print("directions", 2 * n, "cases", len(cases), "cliques", tot, "fails", bad, flush=True)
    return bad


if __name__ == "__main__":
    data = read(sys.argv[1])
    failures(data)
    N, B, t, Q = data
    assert (N, B) == (2500, 8)
    cases, weights = conditional(data)
    T = (4, 4, -2)
    U = cases[T]
    d = weights[T]
    a = U[2, 2, 4] + U[2, 4, 2]
    b = U[1, 1, 4] + U[1, 4, 1]
    print("triple", T, "total", d, "masses", a, b)
    print("at 5000, A and 4A+B", Fraction((N - 3) * a, d), Fraction((N - 3) * (4 * a + b), d))
    assert 8 * d // a + 3 == 2369
    assert 32 * d // (4 * a + b) + 3 == 2293
    if len(sys.argv) > 2:
        for n in map(int, sys.argv[2:]):
            check(data, n, True)
    else:
        assert check(data, 2353) == 0 and check(data, 2354) > 0
        print("PASS ordinary cap threshold, improved cut and refutations")
