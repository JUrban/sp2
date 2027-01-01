from analyze import *


def options(T):
    D = set()
    for c, h in combinations(T, 2):
        if Q[c ^ h]:
            continue
        L = [t for t in T if t not in (c, h)]
        good = any(
            all(Q[z ^ t] == int(t in (c, h)) for t in T)
            and all(z ^ u ^ v not in (c, h) for u, v in combinations(L, 2))
            for z in range(256)
        )
        if not good:
            continue
        B = [t for t in L if Q[t ^ c] and Q[t ^ h]]
        C = [t for t in L if Q[t ^ c] and not Q[t ^ h]]
        F = [t for t in L if not Q[t ^ c] and Q[t ^ h]]
        A = [t for t in L if not Q[t ^ c] and not Q[t ^ h]]
        edges = sum(1 - Q[t ^ u] for t in C for u in F)
        D.add((len(B), edges, len(A)))
    return tuple(sorted(D))


if __name__ == "__main__":
    C = Counter()
    reps = {}
    for l in open(w / "left.res"):
        t = list(map(int, l.split()))
        D = options(t)
        C[D] += 1
        reps[D] = t
    print(len(C))
    for k, v in C.items():
        print(v, reps[k], k)
