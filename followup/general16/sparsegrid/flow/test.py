"""Independent finite counts. Use Python 3.10+ without third-party modules."""

import re
from pathlib import Path
from collections import Counter
from itertools import combinations, product
from functools import reduce
from operator import xor


def check(ok):
    if not ok:
        raise ArithmeticError("test failed")


def mask(S):
    return sum(1 << i for i in S)


def affine(j, b):
    return mask(i for i in range(16) if ((j & i).bit_count() ^ b) & 1)


def index(w):
    return reduce(xor, (i for i in range(16) if w >> i & 1), 0)


def words():
    A = {affine(j, b) for j in range(16) for b in (0, 1)}
    D = {w for w in range(65536) if {(a ^ w).bit_count() for a in A} <= {6, 10}}
    H = {w for w in range(65536) if w.bit_count() % 2 == 0 and index(w) == 0}
    check(len(A) == 32 and len(H) == 2048 and A | D <= H)
    check(Counter(w.bit_count() for w in D) == {6: 448, 10: 448})
    check(all((a == b or (a ^ b).bit_count() >= 8) for a in A for b in A))
    S = {v: Counter((a ^ v).bit_count() for a in A) for v in H - A - D}
    check(all(s == {4: 4, 8: 24, 12: 4} for s in S.values()))
    print("parities", len(A), len(D), "remaining in the extended Hamming code", len(S))
    for b in D:
        T = [a ^ b for a in A if (a ^ b).bit_count() == 6]
        check(len(T) == 16)
        check(all((s & t).bit_count() == 2 for s, t in combinations(T, 2)))
        cnt = Counter(q for w in T for q in combinations([i for i in range(16) if w >> i & 1], 2))
        check(len(cnt) == 120 and set(cnt.values()) == {2})
    slots = {a ^ mask(ij) for a in A for ij in combinations(range(16), 2)}
    check(len(slots) == 32 * 120)
    print("slot parities", len(slots), "words at distance six from each bent word", 16)
    check(16 * 15 * 16 == 16 * 240 and 120 * 4 == 2 * 240)
    check(len(slots) * 4096 == 240 * 65536)
    print("charge 240 for both kinds of site")


def signed(s, sign):
    return tuple(sign[s.index(i)] if i in s else 0 for i in range(1, 16))


def simplex():
    # Five-set construction and the failure of one proposed mixed bound.
    T = [s for s in combinations(range(1, 16), 5) if reduce(xor, s) == 0]
    check(len(T) == 168)
    U = [T[i] for i in (0, 21, 66, 123, 160, 167)]
    # Read the six supports from the displayed array, not just the generator.
    paper = Path(__file__).with_name("flow.tex").read_text(encoding="utf-8")
    table = paper.split(r"\begin{array}{lllll@{\qquad}lllll}")[1].split(r"\end{array}")[0]
    entries = [int(x) for x in re.findall(r"\d+", table)]
    check([tuple(entries[i : i + 5]) for i in range(0, len(entries), 5)] == U)
    print("checked six displayed supports", U)
    check(all(len(set(a) & set(b)) == 1 for a, b in combinations(U, 2)))
    E = [signed(s, v) for s in U for v in product((1, -1), repeat=5) if v.count(-1) % 2 == 0]
    check(
        len(set(E)) == 96
        and max(sum(x * y for x, y in zip(a, b)) for a, b in combinations(E, 2)) <= 1
    )
    for i in range(15):
        for a in (1, -1):
            check(sum(y[i] == a for y in E) == 16)
    print("signed five-sets", len(T) * 32, "construction", len(E), "at each signed index", 16)
    H = [(1,) * 15] + [tuple(1 if i in s else -1 for i in range(1, 16)) for s in U]
    check(max(sum(x * y for x, y in zip(a, b)) for a, b in combinations(H, 2)) <= -1)
    V = [y for y in E if all(sum(x * t for x, t in zip(y, h)) <= 1 for h in H)]
    check(len(V) == 60)
    print("mixed counterexample", len(V), len(H), "total", len(V) + 6 * len(H))


if __name__ == "__main__":
    words()
    simplex()
