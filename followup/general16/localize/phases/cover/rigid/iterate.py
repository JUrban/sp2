from test import q, beta, span, combinations, Counter, os


def run(T, pr=False, avail=2):
    G = {}
    for z in range(256):
        L = [x for x in T if q(z ^ x)]
        if not L:
            return "even"
        if len(L) == 1:
            (h,) = L
            if all(z != h ^ a ^ b for a, b in combinations(T, 2) if h not in [a, b]) and z not in T:
                G.setdefault(h, []).append(z)
    S = {x: {x ^ z for h, Z in G.items() if q(x ^ h) for z in Z} for x in T}
    F = set()
    steps = []
    while True:
        orig = len(F)
        for t in T:
            if t not in F and any(beta(a, b) for a, b in combinations(S[t], 2)):
                F.add(t)
                steps.append("direct")
        for h, Z in G.items():
            C = set(T) - F - {h}
            if any(q(x ^ h) for x in C):
                continue
            if len(C) > 5:
                continue
            for t in C:
                S[t].add(t ^ h)
            while C:
                k, t = min((sum(1 - q(x ^ y) for y in C) - 1, x) for x in C)
                if k > avail:
                    break
                F.add(t)
                steps.append(k)
                C.remove(t)
            if not C and h not in F:
                F.add(h)
                steps.append("mark")
        if len(F) == orig:
            break
    if len(F) == len(T):
        return max([k for k in steps if isinstance(k, int)], default=-1)
    if pr:
        print(
            T,
            "n",
            len(T) - len(F),
            "unfixed",
            sorted(set(T) - F),
            "marks",
            list(G),
            "forced",
            sorted(F),
        )
    return "left" + str(len(T) - len(F))


if __name__ == "__main__":
    for n in (6, 7, 8):
        C = Counter()
        for line in open(os.environ["GR"] + "/b" + str(n)):
            T = list(map(int, line.split()))
            C[run(T, n < 8)] += 1
        print(n, C, flush=True)
