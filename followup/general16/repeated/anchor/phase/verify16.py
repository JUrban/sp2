"""Exact D16+ check by charging two oriented steps and crediting each possible pair.
Only integer arithmetic and the Python standard library are required.
"""

from pathlib import Path
import lzma, json
from fractions import Fraction

scale = 10**8


def compositions(n, t):
    if n == 0:
        if t == 0:
            yield ()
    elif n == 1:
        yield (t,)
    else:
        for i in range(t + 1):
            for a in compositions(n - 1, t - i):
                yield (i,) + a


def expected(k):
    for odd in [False, True]:
        for row in compositions(k // 2 + 1 - odd, 16):
            c = [0] * (k + 1)
            c[int(odd) :: 2] = row
            if c > c[::-1]:
                continue
            if not odd:
                if not sum(c[2::4]) or not sum(c[::4]):
                    continue
                if k == 2 and c[2] % 2 == 0:
                    continue
                if k == 8 and sum(c[2::4]) % 2:
                    continue
            yield tuple(c)


def verify(c, pay):
    k = len(c) - 1
    parity = int(sum(c[1::2]) != 0)
    assert len(pay) == k and all(type(w) == int and w >= 0 for w in pay)
    endpoint = parity == 1 or sum(i * i * v for i, v in enumerate(c)) % (8 * k) == 0
    n = k + int(endpoint)
    cost = [-scale] * n
    saving = [[0] * n for _ in range(n)]
    for a, v in enumerate(c):
        if not v:
            continue
        shift = (a - parity) // 2
        for j in range(n):
            cost[j] += v * pay[(j + shift) % k]
            if a == 0:
                continue
            cost[j] += v * pay[(j - a + shift) % k]
            if j + a < n:
                saving[j][j + a] += v * pay[(j + shift) % k]
        # k<=a can occur only for a=k. With both endpoints present the
        # oriented step starting at j=k can then end at j=0 too.
        if a == k and endpoint:
            saving[0][k] += v * pay[(k + shift) % k]

    def walk(t, stack, surplus):
        if t == n:
            assert surplus >= 0, (c, pay, stack, surplus)
            return
        walk(t + 1, stack, surplus)
        change = cost[t] - sum(saving[j][t] for j in stack)
        walk(t + 1, stack + (t,), surplus + change)

    walk(0, (), 0)
    return 2**n - 1


def run():
    with lzma.open(Path(__file__).with_name("sixteen.json.xz"), "rt") as f:
        data = json.load(f)
    known = {tuple(c): (a, b) for c, a, b in data}
    assert len(known) == len(data)
    for k in (2, 4, 8):
        scores = []
        tests = 0
        for c in expected(k):
            a, b = known.pop(c)
            tests += verify(c, a) + verify(c[::-1], b)
            value = Fraction(sum(a) + sum(b), 2 * k * scale)
            assert 21 * value < 1
            scores.append(value)
        print(
            "order on D16",
            k,
            "profiles",
            len(scores),
            "subsets",
            tests,
            "max fraction",
            max(scores),
        )
    assert not known
    print("D16+ fraction strictly below 1/21")


if __name__ == "__main__":
    run()
