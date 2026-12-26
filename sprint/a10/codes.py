"""Finite code checks for the examples in codes.md. Standard library only."""
from itertools import combinations, product


def span(generators):
    words = [0]
    for g in generators:
        words += [x ^ g for x in words]
    return words


def rank(words):
    basis = {}
    for w in words:
        while w:
            i = w.bit_length()
            if i not in basis:
                basis[i] = w
                break
            w ^= basis[i]
    return len(basis)


def through(n, weight, code, dim):
    assert len(set(code)) == len(code) == 1 << dim and max(code) < 1 << n
    assert min(x.bit_count() for x in code if x) == weight
    supports = [w for w in code if w.bit_count() == weight]
    for i in range(n):
        assert rank(w for w in supports if w & (1 << i)) == dim
    return supports


def four_graphs(n, code):
    assert len(code) == len(set(code)) and max(code) < 1 << n
    distances = [(u, v, u ^ v) for u, v in combinations(code, 2)]
    assert min(w.bit_count() for _, _, w in distances) == 4
    edges = [e for e in distances if e[2].bit_count() == 4]
    for i in range(n):
        adj = {v: set() for v in code}
        for u, v, w in edges:
            if w & (1 << i):
                adj[u].add(v)
                adj[v].add(u)
        seen = set()
        todo = {min(code)}
        while todo:
            u = todo.pop()
            seen.add(u)
            todo.update(adj[u] - seen)
        assert len(seen) == len(code)
    print(f"{n}D binary code, {len(code)} words, all coordinate graphs connected")
    return {w for _, _, w in edges}


def cubes():
    gray = [0, 1, 3, 2]
    best = {sum(gray[int(row[(i+j) % 5])*s % 4] << (2*i) for i in range(5))
            for row in ("01112", "03110", "21310", "21132")
            for j in range(5) for s in (1, 3)}
    assert len(best) == 40
    four_graphs(10, best)
    extra = [459, 711, 492, 846, 141, 900, 989, 994, 503, 833, 263,
             225, 222, 130, 464, 68, 813, 523, 958, 544, 46, 17, 945,
             567, 540, 786, 315, 184, 125, 114, 763, 888]
    extended = best | {1024 + x for x in extra}
    assert len(extended) == 72
    four_graphs(11, extended)

    rows = [0] + [sum(1 << (1+(i+j) % 11) for j in (0, 1, 3, 4, 5, 9)) for i in range(11)]
    words = {x ^ y for x, y in combinations(rows, 2)} | {3 << (2*i) for i in range(6)}
    julin = words | {4095 ^ x for x in words}
    assert len(julin) == 144
    assert len(four_graphs(12, julin)) == 495
    core = [w for w in julin if w < 2048 and w.bit_count() != 10]
    assert len(core) == 71 and max(w.bit_count() for w in core) == 6
    four_graphs(11, core)

    def syndrome(x):
        val = 0
        for i in range(12):
            if x >> i & 1:
                val ^= 16+i
        return val

    hamming = {x for x in range(4096) if syndrome(x) == 0}
    assert len(hamming) == 128
    four_graphs(12, hamming)
    for code in (julin, hamming):
        assert all(sum(x >> i & 1 for x in code)*2 == len(code) for i in range(12))
    assert all(sum((x >> i & 1)*(x >> j & 1) for x in hamming) == 32
               for i, j in combinations(range(12), 2))
    assert all(min(x.bit_count() for x in range(4096) if syndrome(x) == q) == 3
               for q in (28, 29, 30))
    sheets = {}
    for a, b in product(range(6), repeat=2):
        c = (a-b) % 3
        if c:
            label = (29 ^ 30)*(a % 2) ^ (28 ^ 30)*(b % 2) ^ (28 ^ 29 ^ 30)*(c == 2)
        else:
            label = (0, 1, 2)[b % 3]
        sheets[a, b] = c, label
    for (a, b), (c, l) in sheets.items():
        for u, v in product(range(-2, 3), repeat=2):
            d = u*u + u*v + v*v
            k, t = sheets[(a+u) % 6, (b+v) % 6]
            if d == 1:
                assert c != k
                if c and k:
                    assert (l ^ t) in (28, 29, 30)
            if d == 3:
                assert c == k and l != t
    print("13D and 14D layer ingredients and triangular labels verified")


def hexacode():
    omega = [0, 2, 3, 1]
    code = []
    for a, b, c in product(range(4), repeat=3):
        v = (a, b, c, a ^ b ^ c, a ^ omega[b] ^ omega[omega[c]], a ^ omega[omega[b]] ^ omega[c])
        code.append(v)
    assert min(sum(x != 0 for x in v) for v in code[1:]) == 4
    words = [v for v in code if sum(x != 0 for x in v) == 4]
    for i, j in combinations(range(6), 2):
        assert {(v[i], v[j]) for v in words} >= set(product(range(1, 4), repeat=2))
    for k in range(6):
        for f in range(1, 64):
            active = {v[k] for v in words if (f & (16*v[0]+4*v[1]+v[2])).bit_count() % 2}
            assert len(active - {0}) >= 2
    print("12D hexacode support pairs and all 63 nontrivial characters verified")


def qr(seed):
    return span((seed << i) | ((seed.bit_count() % 2) << 17) for i in range(9))


def qr18():
    a, b = qr(313), qr(471)
    assert set(a) & set(b) == {0, 2**18-1}
    assert all((u & v).bit_count() % 2 == 0 for u in a for v in b)
    for code, dual in ((a, b), (b, a)):
        words = through(18, 6, code, 9)
        assert len(words) == 102
        assert all(sum(w >> i & 1 for w in words) == 34 for i in range(18))
        assert any((s ^ t).bit_count() == 6 for s, t in combinations(words, 2))
        for i in range(18):
            for t in dual:
                if t & (1 << i) and t != 2**18-1:
                    assert any(w & (1 << i) and (w & t).bit_count() == 4 for w in words)
        # For a fixed axis pair inspect the masks on the 16 remaining axes.
        for i, j in combinations(range(18), 2):
            pair = (1 << i) | (1 << j)
            tails = [w ^ pair for w in words if (w & pair) == pair]
            assert len(tails) == 10
            full = (2**18-1) ^ pair
            assert all(any(w & (1 << k) for w in tails) for k in range(18) if k not in (i, j))
            sub = (full-1) & full
            while sub:
                assert any((sub & w).bit_count() not in (1, 4) for w in tails)
                sub = (sub-1) & full
    print("18D quadratic-residue pair, all six-support tail tests passed")


def layer(code, b, n, dim):
    assert min((w ^ b).bit_count() for w in code) == 6
    near = [w for w in code if (w ^ b).bit_count() == 6]
    assert rank((1 << n) | w for w in near) == dim + 1
    seen = 1
    for _ in range(n):
        for w in near:
            if (w ^ b) & seen:
                seen |= w ^ b
    assert seen == 2**n-1


def vardy():
    first = [(1 << 16)-1] + [sum(((x >> i) & 1) << x for x in range(16)) for i in range(4)]
    code = span(first)
    through(16, 8, code, 5)
    layer(code, 30856, 16, 5)
    print("16D and 17D affine binary code and two-layer test passed")

    for l, seed in ((14, 471), (15, 1491)):
        mask = (1 << l) - 1
        cols = [((seed << i) | (seed >> (l-i))) & mask for i in range(l)]
        rows = [sum(((v >> i) & 1) << j for j, v in enumerate(cols)) for i in range(l)]
        g1 = [(1 << i) | (cols[i] << l) for i in range(l)]
        g2 = [(1 << (l+i)) | rows[i] for i in range(l)]
        assert all((x & y).bit_count() % 2 == 0 for x in g1 for y in g2)
        for generators in (g1, g2):
            code = span(generators)
            n = 2*l
            assert all(w.bit_count() % 2 == 0 for w in code)
            supports = through(n, 8, code, l)
            if n == 28:
                for k in (1, 2):
                    for deleted in combinations(range(n), k):
                        mask = sum(1 << i for i in deleted)
                        assert rank(g & mask for g in generators) == k
                        for i in range(n):
                            if i not in deleted:
                                assert rank(w for w in supports if not (w & mask) and w >> i & 1) == l-k
                layer(code, 715 | (15538 << 14), 28, 14)
            else:
                assert min((32767 ^ w).bit_count() for w in code) == 7
                through(31, 8, span(generators + [32767 | (1 << 30)]), 16)
    print("Vardy 26D–31D stocks, all coordinate graphs, shortenings and layer tests passed")


if __name__ == "__main__":
    cubes()
    hexacode()
    vardy()
    qr18()

