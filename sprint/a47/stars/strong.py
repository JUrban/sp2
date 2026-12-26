"""Finite tests for the seedless E6/E7 degree caps 37 and 62."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import sys
import sympy as sy

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "a48"))
from exceptional import Shell, bits, dot, mask
from sources import matrix

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


class Strong(Shell):
    def __init__(self, n):
        super().__init__(n)
        self.B = {6: 37, 7: 62}[n]
        self.a, self.b = {6: (21, 8), 7: (23, 20)}[n]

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
            assert W.bit_count() == self.B+4
            assert all((self.A[i] & Z).bit_count() == 3 for i in bits(Z))
            D = W ^ Z
            assert min((self.A[i] & ~W).bit_count() for i in bits(D)) >= 4
            assert sum((self.A[i] & Z).bit_count() == 4 and
                       (self.A[i] & ~W).bit_count() == 4 for i in bits(D)) == 1
            g = sum((self.A[i] & Z).bit_count() == 4 for i in bits(D))
            assert 1 <= g <= 4
            counts[g] += 1
        print("Quadruples through 0 by common neighbors", counts)

    def components(self):
        for size in (2, 3):
            possible = (1 | mask(x) for x in combinations(bits(self.A[0]), size-1))
            tests = [((self.hood(T)^T).bit_count(), self.overlap(T))
                     for T in self.reps(possible, 1)]
            for boundary, overlap in tests:
                if size == 3:
                    assert boundary-1+self.d-3-overlap > self.B
                elif self.n == 6:
                    assert boundary+self.d-1-overlap > self.B
                else:
                    assert boundary == 47 and overlap <= 16
                    assert boundary+self.d-overlap > self.B
                    assert (5*47)**2 > self.B*(5*47+20*32)
            print("Components", size, sorted(tests))
        # R, S are doubled roots. The d transverse vectors below are 4u,
        # with both signs of each of the d/2 lines included.
        r = self.R[0]
        u = [tuple(2*b-a for a, b in zip(r, self.R[i])) for i in bits(self.A[0])]
        for v in self.R:
            for j in range(8):
                assert (self.n-1)*sum(dot(t, v)*t[j] for t in u) == (
                    3*self.d*(8*v[j]-r[j]*dot(r, v)))
        k = self.b+1
        a = F(self.n-4, self.n+2)
        error = F(1, 10**6)
        ceiling = self.d*k+self.d*k*(k-1)//2 - F((k*self.d)**2, self.B)
        if self.n == 6:
            # At t < -0.715 two lists are disjoint.
            assert 6*F(285, 1715)+error < 1
            assert F(57, 100)*7*(1+6*(a+error)) < F(316, 100)**2
            assert 10+8*(14*a-F(316, 100))-14*error > ceiling/2
            gamma = F(965, 100)
            assert gamma*F(965, 1000)*F(1715, 1000) < 16
        else:
            gamma = F(89, 10)
            assert gamma*F(4, 3)*2 < 24
        assert gamma*(1-a)**2*(F(k*k, self.n)-k)-k*(k-1)*error > ceiling
        print("Singleton count", k, "deficit ceiling", ceiling)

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


def cases(s, refined=False):
    d, B = s.d, s.B
    v = d//2-3
    for g in range(2 if refined else 4):
        for h in range(4):
            for t in range(h+1):
                if s.n == 6 and h-t >= 2 and 43-g > B+h:
                    continue
                for l in range(t, d-g+1):
                    k = d-l
                    e = B+h-d-1+g
                    c = B+(0 if refined else 2)-d+t-g
                    demand_l = v*l + 3*t + g*max(0, l-d//2)
                    demand_k = (8*k+g if refined else v*k+2*g) + t*max(0, k-d//2)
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

    def feasible(refined):
        params = list(cases(s, refined))
        found = set()
        for k, degrees in profiles:
            low = sorted(list(degrees)+[1]*(20-k), reverse=True)
            high = sorted([lam-z for z in degrees]+[1]*k, reverse=True)
            for p, e, c, a, b in params:
                if p[-1] == k and sum(low[:e]) >= a and sum(high[:c]) >= b:
                    found.add(p)
        return found

    valid = feasible(False)
    print("E6 candidate parameters", len(valid))
    assert all(g < 3 and k >= 9 and (t < 3 or (g == 2 and k >= 10))
               for g, h, t, k in valid)

    # At a weak q with two or three aligned good contacts T, try the
    # marked neighbor p as label j. Count possible marked source rows.
    for size in (2, 3):
        tests = Counter()
        candidates = (1 | mask(X) for X in combinations(range(1, len(s.R)), size-1))
        for T in s.reps(candidates, 1):
            W = s.hood(T)
            if W.bit_count() > s.B+size:
                continue
            for point in s.reps((1 << i for i in bits(s.U ^ T)), T):
                j, = bits(point)
                g = (s.A[j] & T).bit_count()
                V = W | s.C[j]
                outside = list(bits(s.U ^ V))
                rows = [s.C[i] & ~V for i in bits(s.A[j])]
                for t in range(4):
                    if t > (s.C[j] & ~W).bit_count():
                        continue
                    target = [k for u, _, r, k in valid if g == u and r == t]
                    limit = s.B+size-V.bit_count()+t
                    if limit < 0 or not target:
                        continue
                    assert limit <= len(outside)
                    for labels in combinations(outside, limit):
                        added = mask(labels)
                        upper = sum((row & ~added).bit_count() <= 3 for row in rows)
                        assert upper < min(target)
                        tests[upper] += 1
        print("E6 exterior tests by upper bound, size", size, sorted(tests.items()))
    assert not feasible(True)
    print("E6 refined cases excluded")


if __name__ == "__main__":
    for dim in (6, 7):
        shell = Strong(dim)
        print("Dimension", dim, "B", shell.B)
        shell.components()
        shell.quadruples()
        shell.spreading()
        (six if dim == 6 else seven)(shell)
        shell.cuts()
