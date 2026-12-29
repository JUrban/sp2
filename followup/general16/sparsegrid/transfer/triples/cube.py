"""Find a matching after removing 3-faces from a six-dimensional cube."""

from itertools import combinations, permutations, product


def check(ok):
    if not ok:
        raise ArithmeticError("cube check failed")


def low(m):
    return (m & -m).bit_length() - 1


def bits(s):
    return sum(1 << j for j in s)


def rule(mask, choice):
    return bits(i for i in range(64) if i & mask == choice)


data = []
for support in combinations(range(6), 3):
    for choice in product((False, True), repeat=3):
        data.append((bits(support), bits(i for i, t in zip(support, choice) if t)))
faces = [rule(*p) for p in data]
check(len(set(faces)) == 160 and all(f.bit_count() == 8 for f in faces))
compatible = [bits(j for j, b in enumerate(faces) if (a & b).bit_count() <= 1) for a in faces]
even = bits(i for i in range(64) if i.bit_count() % 2 == 0)
neighbors = [bits(i ^ (1 << k) for k in range(6)) for i in range(64)]


def match(v, target):
    left = v & even
    right = v ^ left
    mate = [None] * 64

    def add(i):
        nonlocal free
        choices = neighbors[i] & free
        while choices:
            j = low(choices)
            free ^= 1 << j
            if mate[j] is None or add(mate[j]):
                mate[j] = i
                return True
            choices &= free
        return False

    count = 0
    while left and count < target:
        i = low(left)
        left ^= 1 << i
        free = right
        if add(i):
            count += 1
    # Check the matching itself.
    pairs = [(i, j) for j, i in enumerate(mate) if i is not None]
    check(len(pairs) >= target)
    check(len(set(i for pair in pairs for i in pair)) == 2 * len(pairs))
    check(all((v >> i) & (v >> j) & 1 and (i ^ j).bit_count() == 1 for i, j in pairs))


def action():
    out = []
    for s in permutations(range(3)):
        for t in permutations(range(3, 6)):
            p = s + t
            m = [bits(i for i, j in enumerate(p) if (x >> j) & 1) for x in range(64)]
            for h in range(0, 64, 8):
                out.append([data.index((m[a], m[b] ^ (h & m[a]))) for a, b in data])
    check(len(out) == 288 and all(g[0] == 0 for g in out))
    return out


group = action()
tested = [0] * 8


def visit(star, pool, v):
    # At eight or more faces the assertion needs no edge.
    n = len(star)
    if n >= 8:
        return
    if n >= 2 and any(tuple(sorted(g[i] for i in star)) < star for g in group):
        return
    tested[n] += 1
    match(v, 32 - 4 * n)
    while pool:
        i = low(pool)
        pool ^= 1 << i
        visit(star + (i,), pool & compatible[i], v & ~faces[i])


full = (1 << 64) - 1
match(full, 32)
visit((0,), compatible[0], full & ~faces[0])
print("Checked matchings without faces and at one through seven faces", *tested[1:])
print("PASS")
