"""Reduce shifts fixing the half-coordinate set. Only subgroup moves are needed."""

F = range(16)


def mask(s):
    return sum(1 << i for i in s)


def inner(a, b):
    return (a & b).bit_count() % 2


C = [mask(i for i in F if inner(i, j) ^ b) for j in F for b in (0, 1)]


def minimum():
    table = [-1] * 65536
    for v in range(65536):
        if table[v] < 0:
            for c in C:
                table[v ^ c] = v
    return table


canon = minimum()
planes = [
    mask([i, j, k, i ^ j ^ k]) for i in F for j in range(i) for k in range(j) if (i ^ j ^ k) < k
]
assert len(planes) == 140


def generators(I):
    for i in range(4):
        yield tuple(x ^ (1 << i) for x in F)
        for j in range(4):
            if i != j:
                yield tuple(x ^ ((x >> j & 1) << i) for x in F)


def orbits(I):
    gens = [f for f in generators(I) if mask(f[i] for i in F if I >> i & 1) == I]

    def walk(v, s):
        for f in gens:
            yield canon[mask(f[i] for i in F if v >> i & 1)], s
        for m in planes:
            assert not inner(m, I)
            yield canon[v ^ (m & I)], (s - 2 * inner(v, m) - (m & I).bit_count()) % 4

    unseen = {
        (v, s)
        for v in set(canon)
        if not inner(v, I ^ 65535)
        for s in range(v.bit_count() % 2, 4, 2)
    }
    while unseen:
        u = min(unseen)
        seen = {u}
        st = [u]
        while st:
            for item in walk(*st.pop()):
                if item not in seen:
                    seen.add(item)
                    st.append(item)
        assert seen <= unseen
        unseen -= seen
        yield (*u, len(seen))


if __name__ == "__main__":
    for I in (0, 255, 65535):
        for v, s, m in orbits(I):
            print(I, v, s, m)
