"""Independent integer audit of the graph claims in sprint/a11/triangle.md.
The roots in Cartesian coordinates are doubled to avoid fractions.
"""
from itertools import product, combinations


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def add(x, y):
    return tuple(a+b for a, b in zip(x, y))


def roots(n):
    D = [x for x in product((-2, 0, 2), repeat=8) if x.count(0) == 6]
    if n == 5:
        return [x for x in D if not any(x[5:])]
    E = D + [x for x in product((-1, 1), repeat=8) if x.count(1) % 2 == 0]
    return [x for x in E if x[6] == -x[7] and (n == 7 or x[5] == x[6])]


def bits(x):
    while x:
        b = x & -x
        yield b.bit_length()-1
        x -= b


def mask(indices):
    result = 0
    for i in indices:
        result |= 1 << i
    return result


def orbit(seed, permutations):
    seen = {seed}
    queue = [seed]
    for x in queue:
        for p in permutations:
            y = mask(p[i] for i in bits(x))
            if y not in seen:
                queue.append(y)
                seen.add(y)
    return seen


def long_paths(left, right, interior, needed, adj):
    # Residual bipartite graph. An interior vertex starts with a self-loop.
    # An alternating path can instead route a path through it.
    if needed <= 0:
        return
    selected = {i:i for i in bits(interior)}
    unused = right
    def reroute(v):
        nonlocal seen
        choices = (adj[v] | 1 << v) & (right | interior) & ~seen
        while choices:
            bit = choices & -choices
            j = bit.bit_length()-1
            seen |= bit
            if j not in selected or reroute(selected[j]):
                selected[j] = v
                return True
            choices &= ~seen
        return False

    count = 0
    for i in bits(left):
        free = adj[i] & unused
        if free:
            bit = free & -free
            selected[bit.bit_length()-1] = i
            unused ^= bit
        else:
            seen = 0
            if not reroute(i):
                continue
            unused = right & ~mask(selected)
        count += 1
        if count == needed:
            break

    # Check only the final paths. Every path from right walks back to
    # left via the interior. Distinct paths use disjoint vertices.
    used = paths = 0
    for end in selected:
        if not (right >> end & 1):
            continue
        paths += 1
        i = end
        assert not used >> i & 1
        used |= 1 << i
        while not left >> i & 1:
            assert i == end or interior >> i & 1
            j = selected[i]
            assert adj[i] >> j & 1 and not used >> j & 1
            i = j
            used |= 1 << i
    assert paths == needed


def check(n, N, d, m, B, eigenvalues):
    R = roots(n)
    ids = {x:i for i, x in enumerate(R)}
    assert len(ids) == len(R) == N
    assert all(dot(x,x) == 8 for x in R)
    allbits = (1 << N)-1
    # Exhibit the given simple-root Gram matrix inside the roots.
    e = [tuple(2*int(i == j) for j in range(8)) for i in range(8)]
    basis = [(1,-1,-1,-1,-1,-1,-1,1), add(e[0], e[1])]
    basis += [tuple(b-a for a,b in zip(e[i], e[i+1])) for i in range(5)]
    basis = basis[1:6][::-1] if n == 5 else basis[:n]
    edges = {(i,i+1) for i in range(3,n)} | {(1,3),(2,4)}
    if n == 5:
        edges = {(1,2),(2,3),(3,4),(3,5)}
    assert all(x in ids for x in basis)
    assert {(i+1,j+1) for i,j in combinations(range(n),2)
            if dot(basis[i],basis[j]) == -4} == edges
    assert all(dot(x,y) in (-4,0) for x,y in combinations(basis,2))
    def reflection(x):
        result = []
        for y in R:
            c, rem = divmod(dot(x,y), 4)
            assert not rem
            result.append(ids[tuple(b-c*a for a,b in zip(x,y))])
        assert len(set(result)) == N
        return result
    perms = list(map(reflection, R))
    assert len(orbit(1 << ids[basis[0]], [perms[ids[x]] for x in basis])) == N
    adj = [mask(i for i, x in enumerate(R) if dot(x,y) == 4) for y in R]
    closed = [adj[i] | 1 << i for i in range(N)]
    assert all(z.bit_count() == d for z in adj)
    # Check an annihilating polynomial on one basis vector, sufficient
    # by transitivity. The factors bound every eigenvalue by inspection.
    vector = [1] + [0]*(N-1)
    for value in (d,*eigenvalues):
        vector = [sum(vector[j] for j in bits(z))-value*vector[i] for i,z in enumerate(adj)]
    assert not any(vector)
    assert min(eigenvalues) == -4 and max(eigenvalues)*2 == d
    if n > 5:
        assert d*(N-B) > 2*N*(m+1)
    def spread(marked, threshold):
        while marked != allbits:
            extra = mask(i for i in bits(allbits ^ marked)
                         if (adj[i] & marked).bit_count() >= threshold)
            if not extra:
                return False
            marked |= extra
        return True
    assert spread(closed[0], 1)
    for i in bits(adj[0]):
        assert spread(1 | 1 << i | (adj[0] & adj[i]), m)
    for i, j in combinations(bits(adj[0]), 2):
        assert spread(closed[0] ^ (1 << i) ^ (1 << j), m)
        L = closed[0] ^ (1 << i) ^ (1 << j)
        assert len(orbit(1, [perms[k] for k in bits(L)])) == N
    def hood(*T):
        z = closed[0]
        for i in T:
            z |= closed[i]
        return z
    choices = list(combinations(bits(adj[0]), m))
    initial = min(hood(*x).bit_count() for x in choices)
    assert initial >= {5:25, 6:45, 7:66}[n]
    if n < 7:
        added = min(hood(*x,i).bit_count() for x in choices
                    for i in range(1,N) if i not in x)
        assert added >= {5:26, 6:47}[n]
    if n == 5:
        assert min(hood(*x).bit_count() for x in combinations(range(1,N),3)) == 25
        assert min(max(hood(*x).bit_count() for x in combinations(T,3))
                   for T in combinations(bits(adj[0]),7)) >= 28
    zero = (0,)*8
    for i in bits(adj[0]):
        seed = {zero, R[0], R[i]}
        shell = {add(x,r) for x in seed for r in R} - seed
        pair = len(shell)+3, max(sum(add(x,r) in shell for r in R) for x in shell)
        assert pair == {5:(89,20),6:(165,34),7:(297,56)}[n]
    # Unordered initial triples F modulo the stabilizer of vertex 0.
    # The opposite triples Z are enumerated without symmetry reduction.
    stabilizer = [p for p in perms if p[0] == 0]
    pending = {1 | (1 << i) | (1 << j) for i,j in combinations(range(1,N),2)}
    count = tests = 0
    while pending:
        f = min(pending)
        pending -= orbit(f, stabilizer)
        count += 1
        near = hood(*bits(f))
        for a,b,c in combinations(bits(allbits ^ near), 3):
            z = (1 << a) | (1 << b) | (1 << c)
            far = closed[a] | closed[b] | closed[c]
            assert not (f & far)
            shared = near & far
            tests += 1
            long_paths(near & ~(far | f), far & ~(near | z), allbits & ~(near | far),
                         B+1-shared.bit_count(), adj)
    print(n, "initial minimum", initial, "unordered F classes", count,
          "opposite triples", tests, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check(5, 40, 12, 3, 17, [6, 2, 0, -2, -4])
    check(6, 72, 20, 4, 33, [10, 2, -2, -4])
    check(7, 126, 32, 3, 55, [16, 4, -2, -4])
