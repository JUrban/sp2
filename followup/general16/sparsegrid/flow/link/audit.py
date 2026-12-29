"""Independent orbit and clique calculation. Python 3, standard library."""

from itertools import combinations, permutations, product
from operator import xor
from functools import reduce
from subprocess import run
from sys import argv


def check(ok):
    if not ok:
        raise ArithmeticError("audit failure")


# Use the four standard unit labels as the initial support.
# Their sum, the omitted label p, is now 15.
def signed(S):
    for eps in product((1, -1), repeat=len(S)):
        yield tuple(x * y for x, y in zip(S, eps))


sets = [t for t in combinations(range(1, 15), 4) if reduce(xor, t) == 15]
V = [v for S in sets for v in signed(S)]
check(len(V) == 896)
idx = {v: i for i, v in enumerate(V)}
check(len(idx) == len(V))
X = (1, 2, 4, 8)
# Verify that each support is a basis. This implies transitivity
# by sign changes and linear index permutations fixing p.
for S in sets:
    check(len({reduce(xor, a, 0) for i in range(5) for a in combinations(S, i)}) == 16)


def orbit(Y):
    # Permute the four basis elements and flip signs off their support.
    out = set()
    for P in permutations(X):
        sub = [sum(b for j, b in enumerate(P) if i >> j & 1) for i in range(16)]
        choices = []
        for y in Y:
            a = sub[abs(y)]
            if a in X:
                choices.append([a if y > 0 else -a])
            else:
                choices.append([a, -a])
        out.update(tuple(sorted(t, key=abs)) for t in product(*choices))
    return out


Vset = list(map(frozenset, V))


def scalar(i, j):
    s = Vset[j]
    return sum(int(a in s) - int(-a in s) for a in V[i])


def matrix(rows):
    return str(len(rows)) + "\n" + "\n".join("".join(str(int(x)) for x in r) for r in rows) + "\n"


def audit():
    # Test the clique threshold on both sides.
    data = "".join(matrix([[i != j for j in range(n)] for i in range(n)]) for n in (14, 15))
    compare = [(14, 0), (15, 1)]
    for level in (-4, -2, -1):
        pool = {v for v in V if scalar(idx[X], idx[v]) == level}
        while pool:
            y = min(pool, key=lambda v: idx[v])
            O = orbit(y)
            check(y in O and O <= pool)
            pool -= O
            B = [
                i
                for i in range(len(V))
                if level <= scalar(idx[X], i) <= 0 and level <= scalar(idx[y], i) <= 0
            ]
            print(
                "product",
                level,
                "representative",
                y,
                "orbit",
                len(O),
                "compatible",
                len(B),
                flush=True,
            )
            data += matrix([[level <= scalar(i, j) <= 0 for j in B] for i in B])
            compare.append((len(B), 0))
    check(len(compare) == 7)
    result = run([argv[1]], input=data, text=True, capture_output=True, check=True)
    lines = result.stdout.splitlines()
    check(len(lines) == len(compare))
    for line, pair in zip(lines, compare):
        n, yes, nodes = map(int, line.split())
        print(n, yes, nodes)
        check((n, yes) == pair and nodes > 0)
    print("verified")


if __name__ == "__main__":
    audit()
