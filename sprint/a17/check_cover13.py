"""Verify the piecewise-linear rounding lemma in cover13.md, using integers."""
from itertools import combinations, combinations_with_replacement, permutations

EDGES = tuple(combinations(range(5), 2))
CUTS = tuple(tuple(int((i in s) != (j in s)) for i, j in EDGES) for s in EDGES)
STARS = tuple(tuple(k for k, e in enumerate(EDGES) if i in e) for i in range(5))
COST = (0, 1, 4, 9, 16, 25, 36, 49, 69, 91, 100)


def mask(x):
    q = [COST[min(x[j] - x[i], 20 - x[j] + x[i])] for i, j in EDGES]
    loss = 600 - sum(q)
    assert loss >= 0
    stars = [sum(q[k] for k in star) for star in STARS]
    answer = 0
    for bit, cut in enumerate(CUTS):
        if any(2 * (a - 100*b) > loss for a, b in zip(q, cut)):
            continue
        if any(sum(q) - a > 600 - 100*b for a, b in zip(q, cut)):
            continue
        if any(sum(q) - a > 600 - 100*sum(cut[k] for k in star)
               for a, star in zip(stars, STARS)):
            continue
        answer |= 1 << bit
    return answer


def main():
    allowed = {x: mask((0,) + x)
               for x in combinations_with_replacement(range(21), 4)}
    count = 0
    for x in combinations_with_replacement(range(20), 4):
        for perm in permutations(range(4)):
            v = list(x)
            good = allowed[x]
            for i in perm:
                v[i] += 1
                if i < 3 and v[i] > v[i+1]:
                    break
                good &= allowed[tuple(v)]
            else:
                assert good, (x, perm)
                count += 1
    assert count == 20**4
    print("Rounding check passed for", len(allowed), "vertices and", count, "simplices")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so assertions are active")
    main()
