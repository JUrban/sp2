"""Finite tests for the seedless E6/E7 degree caps 39 and 64."""
from collections import Counter
from functools import cache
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
        self.B = {6: 39, 7: 64}[n]
        self.a, self.b = {6: (17, 7), 7: (23, 20)}[n]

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
            if self.n == 6:
                assert W.bit_count() in {41, 43}
                assert min((self.C[j] & ~W).bit_count() for j in bits(self.U ^ Z)) >= 45-W.bit_count()
                counts[W.bit_count()] += 1
            else:
                assert W.bit_count() == 66
                weak = mask(i for i in bits(self.U ^ Z)
                            if (self.A[i] & ~W).bit_count() < 7)
                assert weak.bit_count() <= 4
                assert sum((self.C[i] & ~W).bit_count() <= 5
                           for i in bits(self.U ^ Z)) <= 1
                counts[W.bit_count()] += 1
        print("Quadruples through 0 by closed size", counts)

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
        # In E6 either use one fewer large intersection or save one
        # on each of four small intersections.
        pairs = z*k*(k-1)+(self.d-2*z)*edges
        if self.n == 6:
            assert edges == 21 and 2*edges > 4*k
            assert 5*4//2-5*5//4 == 4
            assert 6*F(15, 17)+F(1, 10**6) < 6
            pairs -= 8
            # Verify the moment identity on the transverse common contacts.
            r = self.R[0]
            lines = [tuple(2*b-a for a, b in zip(r, self.R[i])) for i in bits(self.A[0])]
            for v in self.R:
                for j in range(8):
                    assert 5*sum(dot(t, v)*t[j] for t in lines) == (
                        3*self.d*(8*v[j]-r[j]*dot(r, v)))
        assert (k*self.d)**2 > self.B*(k*self.d + pairs)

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
        all_points = []
        for vertex in P.minimized_generators():
            assert vertex.is_point()
            d = int(vertex.divisor())
            assert 0 < d <= 10**6
            w = tuple(F(int(x), d) for x in vertex.coefficients())
            tight = mask(i for i in bits(W ^ T) if dot(w, self.R[i]) == 4)
            all_points.append((tight, w))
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
            assert all(dot(u, w) <= -2 for S, u in low.items()
                       for Y, w in all_points if (Y & ~S).bit_count() >= 9)
        else:
            t = F(2) if self.n == 6 else F(8, 3)
            assert all(dot(u, self.R[0]) == t for u in low.values())
            assert all(dot(u, v) == t or abs(dot(u, v)-t) >= 1
                       for u, v in combinations(low.values(), 2))
            if self.n == 6:
                assert all(dot(u, v) == t or dot(u, v) <= -1 for u, v in combinations(low.values(), 2))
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
        if self.n == 6:
            graph = sy.Matrix([[int(x >> i & 1) for i in range(N)] for x in self.A])
            D = sy.Matrix(self.R)
            H = D*D.T
            assert D.rank() == 6 and H*H == 96*H and graph*D == 10*D
            assert graph.eigenvals() == {20: 1, 10: 6, 2: 20, -2: 30, -4: 15}
            assert all(16*k-F(3, 8)*k*k > 3*(N-k) for k in range(18, 22))
            assert self.d*22 > 6*N
        else:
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

    four_missing(s)
    four_good(s)
    three_good(s, feasible(3))
    exterior(s, 2, feasible(2))
    assert not feasible(1)


def reps(s, size):
    candidates = (1 | mask(X) for X in combinations(range(1, len(s.R)), size-1))
    return s.reps((T for T in candidates if s.hood(T).bit_count() <= s.B+size), 1)


def four_missing(s):
    # Cover all neighbor requirements at q by at most 'budget' more
    # exterior labels. A row can miss three freely, four if admissible.
    @cache
    def allowed(omitted):
        return s.hood(omitted).bit_count() <= 43

    @cache
    def choices(row, budget):
        n = row.bit_count()
        if n > budget+4:
            return []
        return [row ^ mask(part) for m in (4, 3) if n-m <= budget
                for part in combinations(bits(row), m)
                if m == 3 or allowed(mask(part))]

    def cover(rows, forbidden, budget):
        if budget < 0:
            return False
        rows = [r for r in rows if r.bit_count() > 4 or
                (r.bit_count() == 4 and not allowed(r))]
        if not rows:
            return True
        row = max(rows, key=int.bit_count)
        if row.bit_count() > budget+4:
            return False
        demand = sum(max(1, r.bit_count()-4) for r in rows)
        cap = sum(sorted((sum((r >> j) & 1 for r in rows)
                          for j in bits(s.U ^ forbidden)), reverse=True)[:budget])
        if demand > cap:
            return False
        return any(not (P & forbidden) and
                   cover([r & ~P for r in rows if r != row], forbidden, budget-P.bit_count())
                   for P in choices(row, budget))

    @cache
    def possible(j, G, X, K):
        extra_good = s.U & ~(s.C[j] | s.hood(X))
        for n in range(5-G.bit_count()):
            for items in combinations(bits(extra_good), n):
                T = G | mask(items)
                W = s.hood(T)
                if W & X:
                    continue
                V = W | (s.C[j] ^ X)
                budget = s.B+T.bit_count()-V.bit_count()
                if budget >= 0 and cover([s.C[i] & ~V for i in bits(K & ~T)], X, budget):
                    return True
        return False

    count = 0
    for Z in reps(s, 4):
        W = s.hood(Z)
        for n in range(s.B+5-W.bit_count()):
            for other in combinations(bits(s.U ^ W), n):
                J = s.U ^ W ^ mask(other)
                Q = mask(j for j in bits(s.U ^ Z ^ J) if (s.A[j] & J).bit_count() <= 4)
                while Q:
                    old = Q
                    for j in bits(old):
                        if not possible(j, J & s.A[j], Z & s.A[j], s.A[j] & ~(Z | Q)):
                            Q ^= 1 << j
                    assert old != Q
                count += 1
    print("E6 four omissions, good sets", count, "local tests", possible.cache_info().misses)


def four_good(s):
    # Start at a weak q with four good contacts, try all occupied
    # shells Q, and rule out any adjacent marked bad site j.
    tests = 0
    for T in reps(s, 4):
        W = s.hood(T)
        for n in range(s.B+5-W.bit_count()):
            for extra in combinations(bits(s.U ^ W), n):
                Q = W | mask(extra)
                M = mask(i for i in bits(Q ^ T) if (s.C[i] & ~Q).bit_count() <= 3)
                for j in bits(M):
                    tests += 1
                    G = T & s.A[j]
                    X = s.C[j] & ~Q
                    L = s.A[j] & ~(M | T | X)
                    E = s.hood(X) & ~s.C[j]
                    budget = s.B+3-21+G.bit_count()-E.bit_count()
                    if budget < 0:
                        continue
                    free = s.U & ~(E | s.C[j])
                    demand = 0
                    rows = 0
                    for i in bits(L):
                        limit = 3 if (s.A[i] & X).bit_count()+3-X.bit_count() < 2 else 4
                        gap = (s.A[i] & (free | G)).bit_count()-limit
                        if gap > 0:
                            rows |= 1 << i
                            demand += gap
                    caps = sorted(((s.A[e] & rows).bit_count() for e in bits(free)), reverse=True)
                    assert demand > sum(caps[:budget])
    print("E6 four good contacts, tests", tests)


def three_good(s, valid):
    # At a weak q try all present sets Q and rule out any adjacent
    # marked bad site, using the incidence test for each such site.
    minimum = {(g, t): min(k for x, _, y, k in valid if g == x and t == y)
               for g, t in {(x, y) for x, _, y, _ in valid}}
    count = 0
    peak = 0
    for T in reps(s, 3):
        W = s.hood(T)
        b = s.B+3-W.bit_count()
        candidates = [i for i in bits(s.U ^ T) if (s.C[i] & ~W).bit_count() <= b+3]
        for n in range(b+1):
            for extra in combinations(bits(s.U ^ W), n):
                Q = W | mask(extra)
                M = mask(i for i in candidates if (Q >> i & 1) and (s.C[i] & ~Q).bit_count() <= 3)
                count += 1
                passes = 0
                while M:
                    old = M
                    for i in bits(old):
                        g = (T & s.A[i]).bit_count()
                        t = (s.C[i] & ~Q).bit_count()
                        if ((T | M) & s.A[i]).bit_count() < minimum.get((g, t), s.d+1):
                            M ^= 1 << i
                    assert M != old
                    passes += 1
                peak = max(peak, passes)
    print("E6 three good contacts, shells", count, "passes at most", peak)


def exterior(s, size, valid):
    tests = early = 0
    for T in reps(s, size):
        W = s.hood(T)
        for point in s.reps((1 << i for i in bits(s.U ^ T)), T):
            j, = bits(point)
            g = (s.A[j] & T).bit_count()
            V = W | s.C[j]
            outside = list(bits(s.U ^ V))
            rows = [(i, s.C[i] & ~V) for i in bits(s.A[j])]
            for t in range(4):
                if t > (s.C[j] & ~W).bit_count():
                    continue
                candidates = [k for u, _, r, k in valid if g == u and r == t]
                limit = s.B+size-V.bit_count()+t
                if limit < 0 or not candidates:
                    continue
                target = min(candidates)
                assert limit <= len(outside)
                sets = [mask(absent) for absent in combinations(bits(s.C[j] & ~W), t)]
                for labels in combinations(outside, limit):
                    added = mask(labels)
                    possible = [i for i, row in rows if (row & ~added).bit_count() <= 3]
                    if len(possible) < target:
                        early += 1
                        continue
                    for X in sets:
                        upper = sum((s.C[i] & (~(V | added) | X)).bit_count() <= 3
                                    for i in possible if not (X >> i & 1))
                        assert upper < target
                        tests += 1
    print("E6 exterior tests, size", size, "early exits", early, "full tests", tests)


if __name__ == "__main__":
    for dim in (6, 7):
        shell = Strong(dim)
        print("Dimension", dim, "B", shell.B)
        shell.components()
        shell.quadruples()
        shell.spreading()
        (six if dim == 6 else seven)(shell)
        shell.cuts()
