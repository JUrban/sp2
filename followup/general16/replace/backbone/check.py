"""Verify the linear inequalities in half.pdf using only integer arithmetic.

Run with Python 3.10+ and the standard library from any directory.
"""

from pathlib import Path
from itertools import product
import json

BITS = range(16)
FULL = 65535
WORDS = [sum((((i & a).bit_count() & 1) ^ b) << i for i in BITS) for b in range(2) for a in BITS]
BASIS = [WORDS[j] for j in (1, 2, 4, 8, 16)]
MASKS = {
    15: (140, 30, {0, 15}),
    831: (840, 48, {0}),
    854: (448, 32, {0}),
}
GEN = [
    tuple(i ^ 1 for i in BITS),
    tuple(i ^ ((i >> 1) & 1) for i in BITS),
    tuple(((i << 1) & 15) | (i >> 3) for i in BITS),
]


def check(ok, *info):
    if not ok:
        raise ArithmeticError(*info)


def perm(m, pi):
    return sum(1 << pi[i] for i in BITS if (m >> i) & 1)


def affine(pi):
    check(sorted(pi) == list(BITS), pi)
    for i, j in product(BITS, repeat=2):
        check(pi[i ^ j] == pi[i] ^ pi[j] ^ pi[0], pi)


def orbit(m, permutations, masks=()):
    run = [m]
    seen = {m}
    for v in run:
        for w in [perm(v, p) for p in permutations] + [v ^ h for h in masks]:
            if w not in seen:
                seen.add(w)
                run.append(w)
    return seen


def signs(w):
    return tuple(1 - 2 * ((w >> i) & 1) for i in BITS)


def pairs(mask):
    return [(j, k) for j in BITS if (mask >> j) & 1 for k in BITS if not (mask >> k) & 1]


def rows(mask):
    return [
        tuple(x * (1 - 4 * (i == j or i == k)) for i, x in enumerate(signs(w)))
        for w in WORDS
        for j, k in pairs(mask)
    ]


def masks():
    for g in GEN:
        affine(g)
    union = set(WORDS)
    for a, (count, _, _) in MASKS.items():
        labels = orbit(a, GEN)
        check(len(labels) == count, a, len(labels))
        union.update(labels)
        union.update(FULL ^ p for p in labels)
    all_codes = {p for p in range(FULL + 1) if all((p & h).bit_count() % 2 == 0 for h in BASIS)}
    check(union == all_codes and len(union) == 2048)
    print("Covered all 2048 masks including the 32 affine ones")


def verify(mask, data):
    generators, certs = data
    _, count, ties = MASKS[mask]
    check(len(certs) == count)
    for g in generators:
        affine(g)
        check(perm(mask, g) == mask)
    terms = rows(mask)
    covered = set()
    tight = set()
    maxtotal = 0
    for m, d, coeff in certs:
        check(type(m) is int and 0 <= m <= FULL and type(d) is int and d > 0)
        check(
            all(
                type(j) is int and type(p) is int and 0 <= j < len(terms) and p > 0
                for j, p in coeff
            )
        )
        val = sum(p for j, p in coeff)
        check(val <= 2 * d, mask, m, val, d)
        maxtotal = max(maxtotal, val)
        for i, v in enumerate(signs(m)):
            check(sum(terms[j][i] * p for j, p in coeff) == d * v, mask, m, i)
        if val == 2 * d:
            tight.add(m)
        wordset = orbit(m, generators, BASIS)
        check(covered.isdisjoint(wordset), m)
        covered.update(wordset)
    check(len(covered) == 65536 and tight == ties, mask, len(covered), tight)
    print(
        "mask",
        mask,
        "certificates",
        count,
        "signs",
        len(covered),
        "possible ties",
        sorted(tight),
        "max sum",
        maxtotal,
    )


def main():
    masks()
    data = json.loads(Path(__file__).with_name("rows.json").read_text())
    for mask in MASKS:
        verify(mask, data[str(mask)])
    print("PASS")


if __name__ == "__main__":
    main()
