from triage import *


def fast(m):
    q, s, A, M = make(m)
    I = s >= 4
    R = A / M
    v = set()
    J = []
    for i, t in enumerate(q):
        key = tuple(sorted(zip(m, t)))
        if key in v:
            continue
        v.add(key)
        J.append(i)
    J = np.array(J)
    S = np.array([i for i in J if s[i] >= 4])
    blocks = [[i for i, x in enumerate(m) if x == k] for k in sorted(set(m))]
    orders = it.product(*(list(it.permutations(block)) for block in blocks))
    U = np.zeros((len(S), len(J)))
    count = 0
    h = np.array(q)
    for p in orders:
        JJ = np.ravel_multi_index(h[J][:, sum(p, ())].T, np.array(m) + 2)
        U += R[np.ix_(S, JJ)]
        count += 1
    U /= count
    z = linprog(
        -np.ones(len(S)), -U[:, 1:].T, np.ones(len(J) - 1), bounds=(0, None), method="highs-ds"
    )
    print(
        m,
        len(J),
        round(1 - z.fun, 8) if z.success else z.message,
        round(time.perf_counter() - tick, 2),
        flush=True,
    )


if __name__ == "__main__":
    import sys

    for m in ([(4, 4, 4, 4)] + list(allparts())[:-1])[int(sys.argv[1]) :: int(sys.argv[2])]:
        tick = time.perf_counter()
        fast(m)
