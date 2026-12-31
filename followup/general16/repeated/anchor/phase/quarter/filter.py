"""Root systems remaining at occupied mass at least 64/5 in dimension 16.
Standard Python, exact integers. Each norm/mean column is scaled by 8.
"""

from collections import Counter
from math import isqrt, prod

# type, rank, roots, occupancy denominator, determinant, 2-rank,
# 8 times the largest norm of a shortest representative in a 2-torsion
# class, 8 times the largest mean such norm over a binary subgroup
blocks = []
for m in range(1, 17):
    v = (m + 1) if m % 2 else 0
    blocks.append((f"A{m}", m, m * (m + 1), m + 1, m + 1, m % 2, 2 * v, v))
    if m >= 4:
        d = 2 - m % 2
        blocks.append(
            (f"D{m}", m, 2 * m * (m - 1), m, 4, d, 8 if m % 2 else 2 * m, 4 if m % 2 else m + 2)
        )
blocks.extend(
    [("E6", 6, 72, 7, 3, 0, 0, 0), ("E7", 7, 126, 10, 2, 1, 12, 6), ("E8", 8, 240, 16, 1, 0, 0, 0)]
)


def systems(D):
    choices = [s for s in blocks if D * s[3] ** 2 <= 400]

    def rec(rows, rank, roots, start):
        if (roots + 32) ** 2 * D >= 512**2:
            yield rows
        for j in range(start, len(choices)):
            s = choices[j]
            if rank + s[1] <= 16:
                yield from rec(rows + [s], rank + s[1], roots + s[2], j)

    yield from rec([], 0, 0, 0)


def test(D, S):
    r = sum(s[1] for s in S)
    d = prod(s[4] for s in S)
    if r == 16 and (d % D or isqrt(d // D) ** 2 != d // D):
        return
    u = sum(s[5] for s in S)
    b = 2 if D % 2 == 0 else 0
    h = max(0, (u - 16 + r - b + 1) // 2)
    if h:
        if sum(s[6] for s in S) < 32:
            return
        q = 2**h
        if sum(s[7] for s in S) * q < 32 * (q - 1):
            return
    return r, d, h


def main():
    count = Counter()
    keep = Counter()
    for D in range(5, 101):
        if D % 4 not in (0, 1) or D % 16 == 0:
            continue
        for S in systems(D):
            count[D] += 1
            v = test(D, S)
            if v is None:
                continue
            keep[D] += 1
            r, d, h = v
            print(
                "D",
                D,
                "root factors",
                " ".join(s[0] for s in S),
                "rank",
                r,
                "det",
                d,
                "required glue rank",
                h,
            )
            if D != 100:
                assert D in (8, 12) and h == 0
                assert sum(s[6] for s in S) < 32
                # The only odd-primary classes here are from E6 and A2.
                assert all(s[0] in ("A1", "A2", "A3", "D5", "D6", "D7", "E6") for s in S)
                assert sum(4 * (s[0] == "E6") + 2 * (s[0] == "A2") for s in S) < 12
            else:
                assert [s[0] for s in S] == ["A1"] * 10
    print("before", sum(count.values()), dict(count))
    print("after", sum(keep.values()), dict(keep))
    assert keep == {8: 13, 12: 1, 100: 1}


if __name__ == "__main__":
    main()
