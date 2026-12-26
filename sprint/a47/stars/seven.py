"""Finite tests for the strengthened seedless E7 result in seven.md."""
from strong import Counter, F, Strong, bits, combinations, dot, mask, matrix, ppl, sy
from graph import orbit


class OrderedShell(Strong):
    def reps(self, candidates, fixed):
        gens = [g for g in self.perms if all(g[i] == i for i in bits(fixed))]
        pending = set(candidates)
        while pending:
            x = min(pending)
            pending -= orbit(x, gens)
            yield x


def small(s, size):
    # All low-boundary sets, up to symmetries fixing label zero.
    pool = [1]
    for _ in range(2, size+1):
        pool = list(s.reps((T | 1 << j for T in pool for j in bits(s.U ^ T)
                            if (s.hood(T) | s.C[j]).bit_count() <= s.B+size), 1))
    return pool


def cuts(s, m):
    counts = Counter()

    def rec(T, W, U):
        k = T.bit_count()
        upper = min((len(s.R)-s.B)//2, k+U.bit_count())
        assert k < m or W.bit_count() > s.B+k
        if upper < max(m, W.bit_count()-s.B):
            return
        counts[k] += 1
        costs = {j: (s.C[j] & ~W).bit_count() for j in bits(U)}
        for point in s.reps((1 << j for j in costs), T):
            j, = bits(point)
            if W.bit_count()+costs[j] > s.B+upper:
                continue
            remaining = mask(i for i in costs if costs[i] <= costs[j] and i != j)
            rec(T | point, W | s.C[j], remaining)

    rec(1, s.C[0], s.U ^ 1)
    print("Cuts, nodes by depth", sorted(counts.items()))


def pair_faces(s):
    T = 1 | (1 << next(bits(s.A[0])))
    assert len(list(s.reps((1 << i for i in bits(s.A[0])), 1))) == 1
    W = s.hood(T)
    assert W.bit_count() == 49
    V = [ppl.Variable(i) for i in range(8)]
    poly = ppl.C_Polyhedron(8, "universe")
    for v in V:
        poly.add_constraint(v <= 4)
        poly.add_constraint(v >= -4)
    poly.add_constraint(V[6]+V[7] == 0)
    for i in bits(W):
        f = sum(a*v for a, v in zip(s.R[i], V))
        poly.add_constraint(3*f <= 8 if T >> i & 1 else f <= 4)
    faces = {}
    all_points = []
    for point in poly.minimized_generators():
        assert point.is_point()
        d = int(point.divisor())
        assert 0 < d <= 10**6
        w = tuple(F(int(x), d) for x in point.coefficients())
        tight = mask(i for i in bits(W ^ T) if dot(w, s.R[i]) == 4)
        all_points.append((tight, w))
        if tight.bit_count() >= 14:
            assert tight.bit_count() == 16
            faces.setdefault(tight, []).append(w)
    assert len(faces) == 12
    assert all((x & y).bit_count() < 14 for x, y in combinations(faces, 2))
    lows = []
    for S, vertices in faces.items():
        u = min(vertices, key=lambda x: dot(x, x))
        assert dot(u, u) == 8
        assert all(dot(w, u) >= 8 for w in vertices)
        lows.append(u)
        partner, = (Y for Y in faces if (Y | S).bit_count() == 27)
        u2 = min(faces[partner], key=lambda x: dot(x, x))
        assert dot(u2, u) == 4
        for Y, w in all_points:
            if Y != partner and (Y | S).bit_count() >= 27:
                assert dot(u, w) <= -2
                assert (Y & partner & ~S).bit_count() <= 7
    assert all(dot(u, v) <= 4 for u, v in combinations(lows, 2))
    print("Pair faces", len(faces), "vertices", len(all_points))


def components(s, shapes):
    s.overlap_faces(False)
    pair_faces(s)
    for size, family in sorted(shapes.items()):
        if size < 4:
            continue
        bounds = set()
        for T in family:
            boundary = s.hood(T).bit_count()-size
            overlap = s.overlap(T)
            bounds.add((boundary, overlap))
            assert boundary+33-size-overlap > s.B
        print("Size", size, "boundary and overlap", sorted(bounds))

    def feasible(p, u):
        S = 46*p+32*u
        return S**2 <= s.B*(S+27*p*(p-1)+32*p*u+8*u*(u-1)+16*(u*u//4))

    # Six selected pairs. Each isolated pair has the full 47 labels.
    for a in range(7):
        S = 46*6+a
        assert S**2 > s.B*(S+30*27-5*F(6-a, 2))
    assert not feasible(0, 10)
    maximum = max(3*p+u for p in range(6) for u in range(10) if feasible(p, u))
    assert maximum <= s.b
    print("Maximum contacts in components of size at most three", maximum)


def opposite_test(s, v, Z, j, G, K):
    # Enumerate the opposite special set, starting with G on the rows.
    X = s.A[j] & Z
    initial = s.hood(G) | (s.C[j] ^ X)
    available = s.U & ~(s.C[j] | s.hood(X))
    K &= ~G

    def rec(forced, stack, g):
        cap = s.B+g-forced.bit_count()
        if cap+v-g < 0:
            return False
        free = s.U ^ forced ^ X
        costs = {i: max(0, (s.A[i] & free).bit_count()+(s.A[i] & Z).bit_count()-v)
                 for i in bits(K)}
        cols = [s.A[i] & K for i in bits(free)]

        def excess(rows, limit=cap):
            demand = sum(costs[i] for i in bits(rows))
            return demand-sum(sorted(((a & rows).bit_count() for a in cols),
                                     reverse=True)[:limit])

        if excess(K, cap+v-g) > 0:
            return False
        if cap >= 0:
            rows = K
            while rows:
                if excess(rows) > 0:
                    break
                rows = max((rows ^ 1 << i for i in bits(rows)), key=excess)
            else:
                return True
        if g < v:
            for i in bits(stack):
                stack ^= 1 << i
                if rec(forced | s.C[i], stack, g+1):
                    return True
        return False

    return rec(initial, available, G.bit_count())


def direct(s, shapes, v):
    counts = Counter()
    survivors = []

    def test(Z, j, omitted):
        W, N = s.hood(Z), s.A[j]
        X, G = N & Z, N & ~(W | omitted)
        free = s.U & ~(W | s.C[j])
        budget = s.B+v-(W | omitted | 1 << j).bit_count()
        assert budget >= 0 and G.bit_count() <= v
        fixed = G
        demands = {}
        for i in bits(N & ~(Z | G)):
            cost = (s.A[i] & (G | free)).bit_count()-v
            # At v=6 there is at most one exterior exclusion. A row
            # assigned to L must itself satisfy the small-boundary test.
            choices = s.A[i] & free
            if cost > budget or (v == 6 and not any(
                    s.hood(s.A[i] & (G | (free ^ mask(extra)))).bit_count() <= s.B+v
                    for extra in combinations(bits(choices), min(budget, choices.bit_count())))):
                fixed |= 1 << i
            elif cost > 0:
                demands[i] = cost
        columns = [s.A[i] & N for i in bits(free)]

        # Opposite shell, keeping the positions excluded by every G row.
        forced = s.hood(G) | (s.C[j] ^ X)
        assert not forced & X
        capacity = s.B+v-forced.bit_count()
        if capacity < 0:
            return
        opposite = s.U ^ forced ^ X
        cols = [s.A[i] & N for i in bits(opposite)]
        need = {i: max(0, (s.A[i] & (X | opposite)).bit_count()-v)
                for i in bits(N & ~(G | X))}

        def rec(K, L, unknown):
            counts["nodes"] += 1
            if sum(need[i] for i in bits(K & ~G)) > sum(
                    sorted(((a & K).bit_count() for a in cols), reverse=True)[:capacity]):
                return
            if sum(demands[i] for i in bits(L)) > sum(
                    sorted(((a & L).bit_count() for a in columns), reverse=True)[:budget]):
                return
            if not unknown:
                counts["leaves"] += 1
                if opposite_test(s, v, Z, j, G, K):
                    survivors.append(((s.A[j] & Z).bit_count(),
                                      {(s.A[i] & Z).bit_count() for i in bits(L)}))
                return
            x = 1 << max(bits(unknown), key=lambda i: demands[i])
            rec(K | x, L, unknown ^ x)
            rec(K, L | x, unknown ^ x)

        rec(fixed, 0, mask(demands))

    for Z in shapes[v]:
        W = s.hood(Z)
        for point in s.reps((1 << i for i in bits(s.U ^ Z)), Z):
            j, = bits(point)
            budget = s.B+v-(W | point).bit_count()
            shared = s.A[j] & ~W
            counts["directions"] += 1
            for n in range(max(0, shared.bit_count()-v), min(shared.bit_count(), budget)+1):
                for omitted in combinations(bits(shared), n):
                    counts["tests"] += 1
                    test(Z, j, mask(omitted))
    valid = {t for t, _ in survivors}
    assert all(not required <= valid for _, required in survivors)
    print("Direct tests, v", v, sorted(counts.items()), "survivors", len(survivors),
          "possible row counts", sorted(valid))


def spectral(s):
    M, lam = matrix(s)
    assert len(M) == 60 and lam == 8
    X = sy.Matrix([[int(x >> i & 1) for i in bits(s.A[0])] for x in M])
    spec = (X.T*X).eigenvals()
    assert spec == {120: 1, 40: 6, 8: 15, 0: 10}

    def possible(r, t, g):
        capacity = s.B+2-33+g-t
        demand = 14*r+t+g*max(0, r-16)
        assert 0 <= capacity <= 60
        for w in range(min(r, capacity)+1):
            z = capacity-w
            gap = 4*(demand-w)-z*r
            if gap <= 0 or gap*gap*60*32 <= 16*z*(60-z)*40*r*(32-r):
                return True
        return False

    survivors = []
    count = 0
    for t in range(3):
        for g in range(3):
            for r in range(t, 33-g):
                if possible(r, t, g) and possible(32-r, g, t):
                    survivors.append((r, t, g))
                count += 1
    assert survivors == [(16, 0, 0), (16, 1, 1)]
    assert all(320*(40+w) < (128+3*w)**2 for w in range(33))
    print("Spectral cases", count, "needing both sides", survivors)


if __name__ == "__main__":
    s = OrderedShell(7)
    s.B, s.a, s.b = 71, 39, 15
    assert 16*(s.a+1) > 5*126
    assert Counter((s.A[i] & s.C[0]).bit_count() for i in bits(s.U ^ s.C[0])) == {
        8: 60, 1: 32, 0: 1}
    m = 41**7
    assert m+22500*m*(m-1)//2 < 10**28
    assert s.B+s.b+F((126-s.B-s.b)*s.b, 126-s.a+s.b) < 92
    assert 126-6-s.B > s.b
    cuts(s, 7)
    spectral(s)
    shapes = {k: small(s, k) for k in (3, 4, 5, 6)}
    components(s, shapes)
    for v in (6, 5, 4, 3):
        direct(s, shapes, v)
