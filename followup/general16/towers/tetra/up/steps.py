"""Exercise the 51 directed moves in up.tex, using two exact binary codes."""

from collections import Counter
from itertools import combinations as choose


def words():
    states = [0]
    for i in range(16):
        states += [z ^ (16 + i) for z in states]
    return {i for i, x in enumerate(states) if not x}


def switched(C):
    R = {0}
    for b in C:
        if b.bit_count() == 4 and b & 3 == 3:
            R |= {x ^ b for x in R}
    D = R | {x ^ 3 for x in C - R}
    assert any(x ^ y not in D for x in D for y in D)
    return D


def bits(U):
    while U:
        t = U & -U
        yield t.bit_length() - 1
        U -= t


def check(C):
    assert len(C) == 2048 and 0 in C
    balls = Counter(w ^ (1 << i) for w in C for i in range(16))
    assert len(balls) == 1 << 15 and set(balls.values()) == {1}
    assert all(w.bit_count() % 2 == 0 for w in C)
    lists = {w: frozenset(v ^ w for v in C if (v ^ w) & 1 and (v ^ w).bit_count() == 4) for w in C}
    assert all(len(s) == 35 for s in lists.values())
    for S in set(lists.values()):
        assert Counter(t for w in S for t in choose(bits(w - 1), 2)) == Counter(
            choose(range(1, 16), 2)
        )
        assert all((u & v).bit_count() <= 2 for u, v in choose(S, 2))
        for i in range(16):
            b = next(w for w in S if w >> i & 1)
            jump = [-2 * ((b >> j) & 1) for j in range(16)]
            for j in bits(b):
                if j != i:
                    jump[j] += 2
            assert jump == [-2 * int(i == j) for j in range(16)]
    # All directed steps can be repeated at their endpoints.
    assert all(b in lists[w ^ b] for w in C for b in lists[w])
    # Generate the component on parities just by the downward steps.
    seen, active = {0}, {0}
    sizes = [1]
    while active:
        active = {w ^ b for w in active for b in lists[w]} - seen
        seen.update(active)
        if active:
            sizes.append(len(active))
    assert seen == C
    print(
        "directions",
        16 + len(lists[0]),
        "local triple systems",
        len(set(lists.values())),
        "levels",
        sizes,
    )
    # Removal of one word tests the proposed 34-contact extension.
    short = C - {0}
    degrees = Counter(sum(w ^ b in short for b in lists[w]) for w in short)
    assert degrees == {34: 35, 35: 2012}
    print("one word missing", sorted(degrees.items()))


if __name__ == "__main__":
    assert __debug__
    C = words()
    check(C)
    check(switched(C))
    print("PASS")
