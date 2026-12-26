"""Boundary and overlap checks for E6 and E7. Doubled Cartesian roots."""
from itertools import combinations
import ppl
from graph import roots, dot, bits, mask, orbit, long_paths


class Shell:
    def __init__(self, n):
        self.n = n
        self.B = {6:36, 7:61}[n]
        self.d = {6:20, 7:32}[n]
        R = self.R = roots(n)
        self.U = (1 << len(R))-1
        self.A = [mask(i for i,x in enumerate(R) if dot(x,y)==4) for y in R]
        self.C = [x | 1<<i for i,x in enumerate(self.A)]
        assert all(x.bit_count() == self.d for x in self.A)
        ids = {x:i for i,x in enumerate(R)}
        self.perms = []
        for x in R:
            p = []
            for y in R:
                c, residue = divmod(dot(x,y),4)
                assert residue == 0
                p.append(ids[tuple(b-c*a for a,b in zip(x,y))])
            assert len(set(p)) == len(R)
            self.perms.append(p)
        assert len(orbit(1,self.perms)) == len(R)

    def hood(self, T):
        z = 0
        for i in bits(T):
            z |= self.C[i]
        return z

    def reps(self, candidates, fixed):
        gens = [g for g in self.perms if all(g[i] == i for i in bits(fixed))]
        pending = set(candidates)
        while pending:
            x = next(iter(pending))
            pending -= orbit(x,gens)
            yield x

    def starts(self, choices, first=False):
        # A triple whose boundary exceeds B, or a quadruple containing
        # only triples of boundary at most B. With first=True require 0.
        if first:
            assert choices == self.U
            triples = ((0,i,j) for i,j in combinations(range(1,len(self.R)),2))
        else:
            triples = combinations(bits(choices),3)
        for i,j,k in triples:
            t = (1<<i) | (1<<j) | (1<<k)
            if self.hood(t).bit_count() > self.B+3:
                yield t
                continue
            for x in bits(choices >> (k+1)):
                f = t | (1<<(x+k+1))
                if all(self.hood(f ^ 1<<v).bit_count() <= self.B+3 for v in (i,j,k)):
                    yield f

    def cuts(self):
        near = tests = 0
        for F in self.reps(self.starts(self.U, True), 1):
            near += 1
            W = self.hood(F)
            for Z in self.reps(self.starts(self.U ^ W), F):
                V = self.hood(Z)
                assert not (F & V)
                tests += 1
                long_paths(W & ~(V|F), V & ~(W|Z), self.U & ~(W|V),
                           self.B+1-(W&V).bit_count(), self.A)
        print(self.n, "first-side representatives", near, "cuts", tests, flush=True)

    def overlap(self, T):
        # y is a contact in a different good component. Coordinates
        # are doubled. Bound equalities on labels outside T.
        V = [ppl.Variable(i) for i in range(8)]
        poly = ppl.C_Polyhedron(8, 'universe')
        for v in V:
            poly.add_constraint(v <= 4)
            poly.add_constraint(v >= -4)
        poly.add_constraint(V[6]+V[7] == 0)
        if self.n == 6:
            poly.add_constraint(V[5]-V[6] == 0)
        S = self.hood(T)
        for i in bits(S):
            form = sum(a*v for a,v in zip(self.R[i],V))
            if not (T >> i & 1):
                poly.add_constraint(form <= 4)
            elif self.n == 6:
                poly.add_constraint(form <= 2)
            else:
                poly.add_constraint(3*form <= 8)
        counts = []
        for g in poly.minimized_generators():
            assert g.is_point()
            y = tuple(map(int,g.coefficients()))
            c = 4*int(g.divisor())
            assert 0 < int(g.divisor()) <= 10**6
            counts.append(sum(dot(y,self.R[i]) == c for i in bits(S ^ T)))
        return max(counts)

    def components(self):
        for size in (2,3):
            # Put a vertex adjacent to every other member at label zero.
            possible = (1 | mask(x) for x in combinations(bits(self.A[0]),size-1))
            tests = [((self.hood(T)^T).bit_count(),self.overlap(T))
                     for T in self.reps(possible,1)]
            for boundary, overlap in tests:
                assert boundary+self.d-(size-1)-overlap > self.B
            print(self.n, "component size", size, "boundary/overlap", sorted(tests),
                  flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for n in (6,7):
        shell = Shell(n)
        shell.components()
        shell.cuts()
