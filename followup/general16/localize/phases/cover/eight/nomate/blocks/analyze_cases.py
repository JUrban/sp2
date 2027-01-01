from collections import Counter
import sys
import lzma


def q(x):
    return ((x >> 4) & x).bit_count() % 2


def basis(T):
    U = {0}
    out = []
    for t in T:
        v = t ^ T[0]
        if v not in U:
            U |= {x ^ v for x in U}
            out.append(t)
    return out


def signature(T):
    return tuple(sorted(sum(q(x ^ y) for y in T) for x in T))


def match(T, U):
    # Enumerate images of a basis and verify every affine
    # dependency by maintaining the partial linear map.
    a = T[0]
    goal = basis(T)
    edges = lambda x, L: sum(q(x ^ y) for y in L)
    degree = {x: edges(x, T) for x in T}
    other = {x: edges(x, U) for x in U}
    for b in U:
        if other[b] != degree[a]:
            continue

        def rec(i, d):
            if i == len(goal):
                return {b ^ d[x ^ a] for x in T} == set(U)
            x = goal[i]
            for y in U:
                if other[y] != degree[x] or y ^ b in d.values():
                    continue
                ext = {x ^ a ^ u: y ^ b ^ v for u, v in d.items()}
                if any(q(u) != q(v) for u, v in ext.items()):
                    continue
                if any((u ^ a in T) != (v ^ b in U) for u, v in ext.items()):
                    continue
                if rec(i + 1, d | ext):
                    return True
            return False

        if rec(0, {0: 0}):
            return True
    return False


def analyze(f, k):
    source = lzma.open(f, "rt") if f.endswith(".xz") else open(f)
    ranks = Counter()
    groups = {}
    for line in source:
        idx, fam, *T = map(int, line.split())
        assert len(T) == len(set(T)) == k
        ranks[len(basis(T))] += 1
        if k == 12:
            key = signature(T)
            reps = groups.setdefault(key, [])
            if not any(match(t, T) for t in reps):
                reps.append(T)
    print("ranks", k, sorted(ranks.items()))
    if k == 12:
        reps = [t for key in sorted(groups) for t in groups[key]]
        print("representatives", len(reps))
        for t in reps:
            print(*t)
    if k == 11:
        assert not ranks
    if k == 12:
        assert ranks == {5: 1726}
    if k == 13:
        assert ranks == {5: 29370, 6: 204714}


if __name__ == "__main__":
    analyze(sys.argv[2], int(sys.argv[1]))
