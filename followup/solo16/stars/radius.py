"""Local completion test for integral stars in R^16.

All exclusions use Python integers.  See Section 9 of stars.pdf.
"""

from collections import Counter
from functools import cache
from math import comb, isqrt
import json
from pathlib import Path
import sys

R2 = 22
CORE = (6, 8)
STRIP = (6, 8, 10, 12)
RADII = range(4, R2 + 1, 2)


def key(a, b, d):
    return min(a, b), max(a, b), d


def initial(a, b, d):
    """Necessary for two centers in the patch, including coincidence."""
    if a == 0 or b == 0:
        return d == a + b
    if d == 0:
        return a == b
    if min(a, b, d) < 4 or (a + b - d) ** 2 > 4 * a * b:
        return False
    if d % 2:
        t = min(a, b)
        if t == 4:
            return False
        # The closed ball about the inner center of squared radius d
        # fits inside the patch if sqrt(t) + sqrt(d) <= sqrt(R2).
        if R2 >= t + d and (R2 - t - d) ** 2 >= 4 * t * d:
            return False
    return True


@cache
def options(a, b, d):
    """Orient each line u so m=x.u >=0. n=2(x-y).u may have either sign."""
    assert 4 <= a <= R2 and 4 <= b <= R2
    p = a - b + d
    out = {}
    bound = isqrt(16 * d)
    h = max(0, (a + 4 - R2) // 2)
    for m in range(h, 1 + isqrt(4 * a)):
        for n in range(-bound if m else 0, bound + 1):
            # determinant for (x,2(x-y),u)
            if (a * n - p * m) ** 2 > (4 * a - m * m) * (4 * a * d - p * p):
                continue
            odd, integral = [], []
            for k in (-1, 1, -2, 2):
                if abs(k) == 2 and a + 4 + k * m > R2:
                    continue
                A = a + 4 * k * k + 2 * k * m
                D = d + 4 * k * k + k * n
                if A > R2:
                    continue
                if not initial(A, b, D):
                    break
                if D % 2:
                    odd.append(key(A, b, D))
                elif abs(k) == 1 and n % 2:
                    integral.append((A, b, D))
            else:
                out[m, n] = odd, integral
    return out


def feasible(a, b, d, ruled_out, marked):
    # When m<h neither contact is known to be full.  Include a
    # rectangle even when some of it could fail the Gram conditions.
    h = max(0, (a + 4 - R2) // 2)
    if h:
        N = isqrt(16 * d - 1) + 1
        for m in (0, h):
            for n in (-N, N):
                yield m, n
    for (m, n), (odd, integral) in options(a, b, d).items():
        if ruled_out.isdisjoint(odd) and marked.isdisjoint(integral):
            yield m, n


def normals(points):
    """Find useful directions. Correctness does not depend on hull construction."""
    pts = sorted({(sign * m, sign * n) for sign in (-1, 1) for m, n in points})
    edges = []
    for x, y in pts:
        while len(edges) >= 2:
            (a, b), (u, v) = edges[-2:]
            if (u - a) * (y - b) > (v - b) * (x - a):
                break
            edges.pop()
        edges.append((x, y))
    for (a, b), (u, v) in zip(edges, edges[1:]):
        yield v - b, a - u, a * v - b * u
    yield 1, 0, 0


def directional(a, b, d, H):
    for i, j, val in normals(H):
        B = i * i * a + 2 * i * j * (a - b + d) + 4 * j * j * d
        if B > 0 and 10**6 * val**2 <= 1037**2 * B:
            if all(10**6 * (i * m + j * n) ** 2 <= 1037**2 * B for m, n in H):
                return (i, j)
    return None


def moments(a, b, d):
    """Sums over 2160 lines of m^i n^(2j-i) in increasing (j,i) order."""
    poly = [1]
    result = []
    for j, C in enumerate([2160, 540, 360, 360]):
        for i, t in enumerate(poly):
            q, r = divmod(C * t, comb(2 * j, i))
            assert r == 0
            result.append(q)
        new = [0] * (len(poly) + 2)
        for i, t in enumerate(poly):
            new[i] += 4 * d * t
            new[i + 1] += 2 * (a - b + d) * t
            new[i + 2] += a * t
        poly = new
    return result


@cache
def basis(m, n):
    return [m**i * n ** (j - i) for j in (0, 2, 4, 6) for i in range(j + 1)]


def dot(c, v):
    return sum(x * y for x, y in zip(c, v))


@cache
def controls(z):
    """60 times degree-six Bernstein coefficients of powers on [z, z+1]."""
    return [
        [
            sum(
                comb(j, k) * z ** (j - k) * comb(i, k) * (60 // comb(6, k))
                for k in range(min(i, j) + 1)
            )
            for j in range(7)
        ]
        for i in range(7)
    ]


def rectangle(a, d, c):
    h = max(0, (a + 4 - R2) // 2)
    N = isqrt(16 * d - 1) + 1
    for x in range(h):
        for y in range(-N, N):
            for u in controls(x):
                for v in controls(y):
                    values = [u[i] * v[j - i] for j in (0, 2, 4, 6) for i in range(j + 1)]
                    if dot(c, values) < 0:
                        return False
    return True


def separates(a, b, d, H, c):
    assert len(c) <= 16 and all(type(x) is int for x in c)
    return (
        dot(c, moments(a, b, d)) < 0
        and all(dot(c, basis(m, n)) >= 0 for m, n in H)
        and rectangle(a, d, c)
    )


def eight(a, b, d, H):
    """If the odd lines with |n|>=3 form a sufficiently small cap, mark."""
    if any(n % 2 and abs(n) > 3 for m, n in H):
        return False
    # Orient every such line with n=+3.
    low = min(-m * (n // 3) for m, n in H if abs(n) == 3)
    p = a - b + d
    det = 4 * a * d - p * p
    if low < 0 or det <= 0 or p < 0:
        return False
    return 4 * (9 * a + 6 * p * low + 4 * d * low**2) > 9 * det


def exceptional(t, H):
    if t != (16, 8, 6):
        return False
    return all(abs(n) == 1 or n % 2 == 0 or abs(n) == 3 and m * n <= -6 for m, n in H)


def prove(cuts, verbose=True, transcript=None):
    if transcript is None:
        transcript = []
    marked = {(a, b, d) for a in RADII for b in RADII for d in (0, 4)}
    ruled_out = set()
    tally = Counter()
    seen = {}
    cases = [(a, b) for a in RADII for b in CORE]
    evens = [(a, b, d) for a, b in cases if a <= R2 - 4 for d in STRIP if initial(a, b, d)]
    odds = [
        (a, b, d)
        for d in range(5, 4 * R2, 2)
        for a, b in cases
        if (a <= R2 - 4 or d <= 15) and initial(a, b, d)
    ]
    goals = {key(a, b, d) for a, b, d in odds if a in CORE}
    while True:
        before = len(ruled_out), len(marked)
        for t in evens:
            if t not in marked:
                H = list(feasible(*t, ruled_out, marked))
                if all(n % 2 == 0 or abs(n) <= 1 for m, n in H):
                    marked.add(t)
                    tally["strip"] += 1
                    transcript.append(["strip", *t])
                elif eight(*t, H):
                    marked.add(t)
                    tally["congruence"] += 1
                    transcript.append(["cap", *t])
                elif exceptional(t, H):
                    marked.add(t)
                    tally["exceptional"] += 1
                    transcript.append(["exceptional", *t])
        for t in odds:
            k = key(*t)
            if k in ruled_out:
                continue
            H = list(feasible(*t, ruled_out, marked))
            if seen.get(t) == len(H):
                continue
            seen[t] = len(H)
            ij = directional(*t, H)
            if ij:
                transcript.append(["direction", *t, *ij])
                ruled_out.add(k)
                tally["direction"] += 1
            elif t in cuts and separates(*t, H, cuts[t]):
                ruled_out.add(k)
                tally["polynomial"] += 1
                transcript.append(["poly", *t])
                if verbose:
                    print("Cut", *t, "options", len(H), "moment sum", dot(cuts[t], moments(*t)))
        if goals <= ruled_out or before == (len(ruled_out), len(marked)):
            if verbose:
                print(dict(tally), "unresolved goals", len(goals - ruled_out))
            return goals <= ruled_out


if __name__ == "__main__":
    data = json.loads(Path(__file__).with_name("cuts.json").read_text())
    cuts = {(a, b, d): c for a, b, d, c in data}
    transcript = []
    if not prove(cuts, transcript=transcript):
        sys.exit("inconclusive")
    if sys.argv[1:] == ["--emit"]:
        print("[\n  " + ",\n  ".join(map(json.dumps, transcript)) + "\n]", file=sys.stderr)
    print("PASS. Squared radius", R2, "gives an even lattice on the core.")
