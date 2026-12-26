"""Finite tests for the seedless E6/E7 degree caps 38 and 64."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import sys
import sympy as sy
import ppl

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "a48"))
from exceptional import Shell, bits, dot, mask
from sources import matrix

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


class Strong(Shell):
    def __init__(self, n):
        super().__init__(n)
        self.B = {6: 38, 7: 64}[n]
        self.a, self.b = {6: (21, 7), 7: (23, 20)}[n]

    def starts(self, choices, first=False):
        for t in super().starts(choices, first):
            if t.bit_count() == 3 or self.hood(t).bit_count() > self.B+4:
                yield t
                continue
            offset = t.bit_length()
            for p in bits(choices >> offset):
                f = t | 1 << (offset+p)
                if all(self.hood(f ^ 1 << i).bit_count() <= self.B+4 for i in bits(t)):
                    yield f

    def quadruples(self):
        counts = Counter()
        for tail in combinations(range(1, len(self.R)), 3):
            Z = 1 | mask(tail)
            W = self.hood(Z)
            if W.bit_count() > self.B+4:
                continue
            assert W.bit_count() == (41 if self.n == 6 else 66)
            assert all((self.A[i] & Z).bit_count() == 3 for i in bits(Z))
            if self.n == 6:
                weak = mask(i for i in bits(self.U ^ Z)
                            if (self.A[i] & ~W).bit_count() < 6)
                assert weak & ~W == 0
                for i in bits(weak):
                    assert (self.A[i] & ~W).bit_count() == 4
                    assert (self.A[i] & Z).bit_count() >= 3
                    assert (self.A[i] & weak).bit_count() <= 4
            else:
                weak = mask(i for i in bits(self.U ^ Z)
                            if (self.A[i] & ~W).bit_count() < 7)
                assert weak.bit_count() <= 4
                assert sum((self.C[i] & ~W).bit_count() <= 5
                           for i in bits(self.U ^ Z)) <= 1
            counts[weak.bit_count()] += 1
        print("Quadruples through 0 by candidate count", counts)

    def components(self):
        for size in (2, 3):
            possible = (1 | mask(x) for x in combinations(bits(self.A[0]), size-1))
            tests = [((self.hood(T)^T).bit_count(), self.overlap(T))
                     for T in self.reps(possible, 1)]
            for boundary, overlap in tests:
                if size == 3:
                    assert boundary-1+self.d-3-overlap > self.B
                elif self.n == 6:
                    assert boundary == 29 and overlap <= 10
                    assert boundary+self.d-overlap > self.B
                    assert 7*116-12*38 == 116+12*20
                else:
                    assert boundary == 47 and overlap <= 16
                    assert (6*47)**2 > self.B*(6*47+30*32)
            print("Components", size, sorted(tests))
        self.overlap_faces(False)
        if self.n == 6:
            self.overlap_faces(True)
        k, z, r = (8, 6, 3) if self.n == 6 else (11, 8, 2)
        edges = ((r-1)*k*k)//(2*r)
        assert k <= self.b+1-(10 if self.n == 7 else 0)
        assert (k*self.d)**2 > self.B*(k*self.d + z*k*(k-1)+(self.d-2*z)*edges)

    def overlap_faces(self, pair):
        T = 1 | (1 << next(bits(self.A[0]))) if pair else 1
        W = self.hood(T)
        threshold = 10 if pair else (7 if self.n == 6 else 9)
        V = [ppl.Variable(i) for i in range(8)]
        P = ppl.C_Polyhedron(8, "universe")
        for v in V:
            P.add_constraint(v <= 4)
            P.add_constraint(v >= -4)
        P.add_constraint(V[6]+V[7] == 0)
        if self.n == 6:
            P.add_constraint(V[5] == V[6])
        for i in bits(W):
            u = sum(a*v for a, v in zip(self.R[i], V))
            if T >> i & 1:
                P.add_constraint((u <= 2) if self.n == 6 else (3*u <= 8))
            else:
                P.add_constraint(u <= 4)
        faces = {}
        for vertex in P.minimized_generators():
            assert vertex.is_point()
            d = int(vertex.divisor())
            assert 0 < d <= 10**6
            w = tuple(F(int(x), d) for x in vertex.coefficients())
            tight = mask(i for i in bits(W ^ T) if dot(w, self.R[i]) == 4)
            if tight.bit_count() >= threshold:
                faces.setdefault(tight, []).append(w)
        low = {}
        for S, vertices in faces.items():
            u = min(vertices, key=lambda x: dot(x, x))
            assert dot(u, u) == 8
            assert all(dot(w, u) >= 8 for w in vertices)
            low[S] = u
        assert len(low) == 12
        assert all((x & y).bit_count() < threshold for x, y in combinations(low, 2))
        if pair:
            assert all(dot(low[x], low[y]) == -5
                       for x, y in combinations(low, 2) if not x & y)
        else:
            t = F(2) if self.n == 6 else F(8, 3)
            assert all(dot(u, self.R[0]) == t for u in low.values())
            assert all(dot(u, v) == t or abs(dot(u, v)-t) >= 1
                       for u, v in combinations(low.values(), 2))
            size = 3 if self.n == 6 else 2
            assert all(any(dot(u, v) != t for u, v in combinations(C, 2))
                       for C in combinations(low.values(), size))
        print("Pair" if pair else "Singleton", "faces", len(low), "at", threshold)

    def spreading(self):
        marked = self.C[0]
        rounds = 0
        while marked != self.U:
            more = mask(i for i in bits(self.U ^ marked)
                        if (self.A[i] & marked).bit_count() >= 4)
            assert more
            marked |= more
            rounds += 1
        N = len(self.R)
        assert self.d*(self.a+1) > 6*N
        assert N-self.B-4 > self.b
        degree = self.B+self.b + F((N-self.B-self.b)*self.b, N-self.a+self.b)
        assert degree < {6: 49, 7: 92}[self.n]
        print("Spreading rounds", rounds, "degree", degree)


def cases(s, weak_cap=3):
    d, B = s.d, s.B
    for g in range(weak_cap+1):
        for h in range(4):
            for t in range(h+1):
                if s.n == 6 and h-t >= 2 and 43-g > B+h:
                    continue
                for l in range(t, d-g+1):
                    k = d-l
                    e = B+h-d-1+g
                    c = B+weak_cap-1-d+t-g
                    demand_l = (d//2-weak_cap)*l + weak_cap*t + g*max(0, l-d//2)
                    if weak_cap == 4:
                        assert s.n == 6
                        demand_l += max(0, l-t-9)
                    demand_k = (d//2-3)*k + 2*g + t*max(0, k-d//2)
                    yield (g, h, t, k), e, c, demand_l, demand_k


def seven(s):
    M, lam = matrix(s)
    n = len(M)
    X = sy.Matrix([[int(x >> i & 1) for i in bits(s.A[0])] for x in M])
    spec = (X.T*X).eigenvals()
    assert spec == {120: 1, 40: 6, 8: 15, 0: 10}

    def possible(size, capacity, need):
        assert 0 <= capacity <= n
        for w in range(min(size, capacity)+1):
            z = capacity-w
            gap = need-w-F(z*size*lam, s.d)
            if gap <= 0 or gap**2 <= F(z*(n-z)*40*size*(s.d-size), n*s.d):
                return True
        return False

    count = 0
    for (_, _, _, k), e, c, a, b in cases(s):
        assert not (possible(s.d-k, e, a) and possible(k, c, b))
        count += 1
    print("E7 cases", count, "spectrum", sorted(spec.items()))


def six(s):
    M, lam = matrix(s)
    assert min((s.C[0] | s.C[i] | s.C[j]).bit_count()
               for i, j in combinations(bits(s.U ^ s.C[0]), 2)) == 43
    full = s.A[0]
    profiles = set()
    L = 0
    count = 0
    while True:
        profiles.add((20-L.bit_count(), tuple(sorted((x & L).bit_count() for x in M))))
        count += 1
        if L == full:
            break
        L = (L-full) & full
    assert count == 2**20
    print("E6 profiles", len(profiles))

    def feasible(weak_cap):
        params = list(cases(s, weak_cap))
        found = set()
        for k, degrees in profiles:
            low = sorted(list(degrees)+[1]*(20-k), reverse=True)
            high = sorted([lam-z for z in degrees]+[1]*k, reverse=True)
            for p, e, c, a, b in params:
                if p[-1] == k and sum(low[:e]) >= a and sum(high[:c]) >= b:
                    found.add(p)
        print("E6 weak cap", weak_cap, "candidate parameters", len(found))
        return found

    # A weak q with four good contacts, adjacent to a marked bad p with
    # h <= 3, requires t = 3 at p. This fact is used in cases(s,4).
    for T in reps(s, 4):
        W = s.hood(T)
        assert all((s.C[j] & ~W).bit_count() >= 4 for j in bits(s.U ^ T))
    for size in (4, 3):
        exterior(s, size, True, None)
        exterior(s, size, False, feasible(size))
    assert not feasible(2)


def reps(s, size):
    candidates = (1 | mask(X) for X in combinations(range(1, len(s.R)), size-1))
    return s.reps((T for T in candidates if s.hood(T).bit_count() <= s.B+size), 1)


def exterior(s, size, four, valid):
    # At a weak q try its good contacts T and marked neighbor j. Bound
    # the number of common marked neighbors, retaining all forced absences.
    tests = Counter()
    for T in reps(s, size):
        W = s.hood(T)
        for point in s.reps((1 << i for i in bits(s.U ^ T)), T):
            j, = bits(point)
            g = (s.A[j] & T).bit_count()
            V = W | s.C[j]
            outside = list(bits(s.U ^ V))
            for t in range(5 if four else 4):
                if t > (s.C[j] & ~W).bit_count():
                    continue
                if four:
                    if t < 3 or g < 3:
                        continue
                    target = 12
                else:
                    candidates = [k for u, _, r, k in valid if g == u and r == t]
                    if not candidates:
                        continue
                    target = min(candidates)
                limit = s.B+size-V.bit_count()+t
                if limit < 0:
                    continue
                assert limit <= len(outside)
                for absent in combinations(bits(s.C[j] & ~W), t):
                    X = mask(absent)
                    rows = [s.C[i] & (~V | X) for i in bits(s.A[j] ^ X)]
                    for labels in combinations(outside, limit):
                        added = mask(labels)
                        upper = sum((row & ~added).bit_count() <= (4 if four else 3)
                                    for row in rows)
                        assert upper < target
                        tests[upper] += 1
    print("E6 exterior tests, size", size, "four omissions", four, sorted(tests.items()))


if __name__ == "__main__":
    for dim in (6, 7):
        shell = Strong(dim)
        print("Dimension", dim, "B", shell.B)
        shell.components()
        shell.quadruples()
        shell.spreading()
        (six if dim == 6 else seven)(shell)
        shell.cuts()
