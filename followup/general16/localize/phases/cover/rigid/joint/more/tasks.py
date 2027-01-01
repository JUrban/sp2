from nine import *


def normalized(T, s):
    best = -1
    for w, a in orient.items():
        A = [a[t] for t in T]
        constraints = [(x >> 4, x ^ y) for x, y in combinations(A, 2) if x ^ y < 16]
        score = sum(all(Q[(j ^ f) * 16 + b] == 0 for f, b in constraints) for j in range(16))
        if score > best:
            best = score
            b = reduce_s[(a[s],)]
            X = tuple(b[x] for x in A)
            choice = b[a[s]], min(tuple(sorted(x ^ u for x in X)) for u in X)
        if best == 16:
            break
    assert choice[0] in (1, 16) and best > 0
    return choice


def hit(U):
    R = {frozenset(F) for J, F in U}
    while R:
        assert all(R)
        n = Counter(t for f in R for t in f)
        s = max(sorted(n), key=n.get)
        R = {f for f in R if s not in f}
        assert 0 < s < 256 and Q[s] == 0
        yield s


def needs(T):
    for A in [T, [exchange(t) for t in T]]:
        if passes(A):
            continue
        for s in hit(options(A, marked(A))):
            yield normalized(A, s)


def submit(path):
    cases = {}
    for line in open(path):
        a, w, *L = line.split()
        if a != "residual":
            continue
        T = list(map(int, L))
        cases[tuple(T)] = (int(w), set(needs(T)))
    return cases


if __name__ == "__main__":
    C = submit("open9")
    J = sorted(set.union(*(S for w, S in C.values())))
    print(len(C), len(J), Counter(s for s, A in J))
    with open("jobs", "w") as f:
        for s, T in J:
            print(s, *T, file=f)
    with open("forced", "w") as f:
        for s, T in J:
            U = [(j, F) for j, F in options(T, marked(T)) if s in F]
            assert U
            print(s, *T, len(U), file=f)
            for j, F in U:
                print(sum(1 << T.index(x) for x in j), len(F), *sorted(F), file=f)
