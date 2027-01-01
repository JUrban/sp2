"""Incidences among the sets lacking a marked or an even receiver."""

from collections import Counter
from itertools import combinations
from pathlib import Path
from eight import Q, beta, canonical, marked, embeddings

here = Path(__file__).resolve().parent


def read(path):
    for line in (here / path).read_text().splitlines():
        yield tuple(map(int, line.split()))


def rank_pair(T):
    L = {0}
    for y in T:
        L.update([x ^ y ^ T[0] for x in L])
    M = sum(all(not beta(x, t ^ T[0]) for t in T) for x in L)
    return len(L).bit_length() - 1, len(L).bit_length() - M.bit_length()


def typ(t):
    return canonical(tuple(t))[0]


def report():
    opened = {typ(t): t for t in read("open8")}
    previous = {typ(t[:8]) for t in read("../../eight/finish/placements")}
    assert len(opened) == 84 and len(previous) == 77 and previous <= opened.keys()
    print(
        "open, previous, common",
        len(opened),
        len(previous),
        len(previous & opened.keys()),
    )
    rank = Counter(rank_pair(t) for t in opened.values())
    print("rank", sorted(rank.items()))
    print(
        "earlier only",
        [
            i
            for i, t in enumerate(read("../../eight/finish/placements"))
            if typ(t[:8]) not in opened
        ],
    )
    print("eight new only")
    for t in opened.values():
        if typ(t) not in previous:
            z = [a for a in range(256) if sum(Q[a ^ b] for b in t) == 1]
            print(
                *t,
                "rank",
                rank_pair(t),
                "single outer inside/outside",
                sum(a in t for a in z),
                sum(a not in t for a in z),
            )
    p = sum(
        embeddings(t)[1] // canonical(t)[1]
        for t in opened.values()
        if rank_pair(t) == (3, 2)
    )
    print("rank-two three-space count", p)
    rows = Counter()
    masses = Counter()
    ranks = Counter()
    for line in (here / "more/open9").read_text().splitlines():
        tag, w, *t = line.split()
        if tag != "no-mark":
            continue
        T = tuple(map(int, t))
        rows8 = [u for u in combinations(T, 8) if marked(u) == {}]
        ranks[rank_pair(T)] += 1
        keys = [typ(u) for u in rows8]
        assert all(k in opened for k in keys)
        k = (
            len(keys),
            sum(h in previous for h in keys),
            sum(rank_pair(u) == (3, 2) for u in rows8),
        )
        rows[k] += 1
        masses[k] += int(w)
    print("nine ranks", sorted(ranks.items()))
    print("residual eights, of which earlier / three-space, nine classes, nine sets")
    for k in sorted(rows):
        print(*k, rows[k], masses[k])
    print("total", sum(rows.values()), sum(masses.values()))
    assert sum(rows.values()) == 2920 and sum(masses.values()) == 31103518740480
    assert sum(k[0] * mass for k, mass in masses.items()) == 77099097600 * 248


if __name__ == "__main__":
    report()
