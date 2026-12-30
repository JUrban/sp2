"""Local incidence inequalities on a clique of classes."""

from profiles import types

TARGET = 146
DEN = 100000
CLASSES = [t for t in types() if t[5] != 73]


def cliques():
    def extend(chosen, used, small, equal, upper, start):
        if chosen:
            yield chosen
        for i in range(start, len(CLASSES)):
            d, side, _, hi, _, _ = CLASSES[i]
            cost = used + d + int(side > 0)
            if cost > 16 or upper * hi * 4 < 1:
                continue
            if (small and side <= 0) or (equal and side < 0):
                continue
            if cost == 16 and (equal or side == 0):
                continue
            yield from extend(
                chosen + [i], cost, small or side < 0, equal or side == 0, min(upper, hi), i
            )

    yield from extend([], 0, False, False, 4, 0)


def verify(table):
    assert len(table) == len(CLASSES)
    for h, entry in zip(table, CLASSES, strict=True):
        assert type(h) is int and 0 <= h <= 2 * DEN
        if entry[5] == 0:
            assert h == 0
    count = 0
    worst = None
    for C in cliques():
        count += 1
        W = sum(CLASSES[i][4] for i in C)
        cost = 0
        for i in C:
            k, B = CLASSES[i][4:]
            cost += k * (2 * (DEN - table[i]) * (W - k) + table[i] * B - TARGET * DEN)
        assert cost <= 0, (C, cost)
        if worst is None or cost > worst:
            worst = cost
    print("classes", len(table), "cliques", count, "largest excess times", DEN, worst)


if __name__ == "__main__":
    from scipy.optimize import linprog
    import numpy as np
    import json

    Z = []
    sizes = np.array([t[4] for t in CLASSES])
    upper = np.array([t[5] for t in CLASSES])
    n = len(CLASSES)
    for C in cliques():
        k = np.bincount(C, minlength=n) * sizes
        W = k.sum()
        v = 2 * (W - sizes)
        Z.append(np.r_[k * (upper - v) / W, -1, -(v @ k) / W])
    Z = np.vstack(Z)
    fit = linprog(
        np.r_[np.zeros(n), 1],
        Z[:, :-1],
        Z[:, -1],
        bounds=[(0, 2 if B else 0) for B in upper] + [(0, None)],
    )
    print(fit.message, fit.fun)
    sol = np.rint(fit.x[:-1] * DEN).astype(int).tolist()
    verify(sol)
    print(sol)
    with open("prices.json", "w") as f:
        json.dump(sol, f)
        f.write("\n")
