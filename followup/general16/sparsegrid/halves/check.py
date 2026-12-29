"""Count the two short shells and their intersections at squared distance five."""

from itertools import combinations, product


def verify(statement):
    if not statement:
        raise ArithmeticError("check failed")


def shells():
    # Coordinates are doubled. Count each signed vector once.
    for i, j in combinations(range(16), 2):
        for x, y in product((-2, 2), repeat=2):
            v = [0] * 16
            v[i] = x
            v[j] = y
            yield 2, v
    for i in range(1, 16):
        for a in range(2):
            h = [j for j in range(16) if (j & i).bit_count() % 2 == a]
            for signs in product((-1, 1), repeat=8):
                v = [0] * 16
                for j, s in zip(h, signs):
                    v[j] = s
                if sum(signs) % 4 == 0:
                    yield 2, v
                    continue
                for j in range(16):
                    if j not in h:
                        for t in (2, -2):
                            v[j] = t
                            yield 3, v
                        v[j] = 0


def dot(u, v):
    return sum(a * b for a, b in zip(u, v))


def check_transfers():
    for length, v in [
        (5, [-1] + [1] * 7 + [2] * 3 + [0] * 5),
        (5, [3] + [1] * 7 + [2] + [0] * 7),
    ]:
        verify(dot(v, v) == 4 * length)
        totals = {(i, j): 0 for i in (2, 3) for j in (2, 3)}
        for i, w in shells():
            d4 = dot(w, w) + 4 * length - 2 * dot(v, w)
            if d4 in (8, 12):
                totals[i, d4 // 4] += 1
        print(v, totals)
        verify(list(totals.values()) == [2, 35, 35, 336])


if __name__ == "__main__":
    from collections import Counter

    counts = Counter(j for j, _ in shells())
    print("Shell counts", dict(counts))
    verify(counts == {2: 4320, 3: 61440})
    check_transfers()
