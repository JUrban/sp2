"""Bounds for open-ball populations in B12 and B20 from a D4 projection."""
import sys
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
from fractions import Fraction as F

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "a17"))
from check_vacancies import check

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def lp(n, s, k, e):
    """Propose an auxiliary polynomial, then check it from scratch."""
    def m(i):
        if i == 0:
            return F(1)
        if i % 2:
            return F(0)
        return F(i-1, n+i-2)*m(i-2)

    def elem(i):
        return m(i+1) - s*m(i) + e*(m(i+2) - s*m(i+1))

    a = [[elem(i+j) for j in range(k+1)] + [F(1)] for i in range(k+1)]
    try:
        for i in range(k+1):
            a[i] = [x/a[i][i] for x in a[i]]
            for j in range(k+1):
                if j != i:
                    a[j] = [x-y*a[j][i] for x, y in zip(a[j], a[i])]
    except ZeroDivisionError:
        return None
    c = [row[-1] for row in a]
    score = (1-s)*(1+e)*sum(c)
    if score <= 0:
        return None
    try:
        with redirect_stdout(StringIO()):
            check(n, s, e, c, int(score))
    except AssertionError:
        return None
    return int(score)


def profile(n, limit):
    scores = [0]+[min(n+1, 63//(64-i)) for i in range(1, 64)]+[n+1]
    for i in range(65, limit+1):
        s = 1-F(64, i)
        scores.append(min(val for k in range(1, 5) for e in range(2)
                          if (val := lp(n, s, k, e)) is not None))
    assert scores == sorted(scores)
    return scores


def boxes(threshold, unit):
    # All even and odd integer vectors by their box minimum costs.
    def descend(depth, first, words):
        if depth == 4:
            yield words
            return
        for k in range(first, unit//2):
            new = ([], [])
            for a in range(-2, 4):
                cost = max(0, a*unit-k-1, k-a*unit)**2
                for p in (0, 1):
                    new[(p+a)%2].extend(b+cost for b in words[p] if b+cost < threshold)
            yield from descend(depth+1, k, new)

    yield from descend(0, 0, ([0], []))


def stack(den, n, limit, bound):
    unit = 48
    scores = profile(n, limit)
    step = den*unit*unit//64
    cost = [scores[limit-i//step] for i in range(step*limit)]
    top = max(sum(cost[i] for i in w)
              for pair in boxes(limit*step, unit) for w in pair)
    print("B", n+4, "fiber capacities", scores)
    print("D4 scale squared", F(1, den), "upper bound", top)
    assert top <= bound


stack(2, 8, 96, 161)
stack(4, 16, 112, 8265)
