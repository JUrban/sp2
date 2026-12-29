"""Independent check of the signed supports, using the C clique code
from the companion proof of the fourteen-coordinate bound."""

from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations, permutations, product
from functools import reduce
from operator import xor
from subprocess import run
from sys import argv
import numpy as np


def check(ok):
    if not ok:
        raise ArithmeticError("verification failed")


def planes(bits):
    return {
        tuple(x for x in range(8) if (x & d).bit_count() % 2 == bits[d - 1]) for d in range(1, 8)
    }


def orientation_counts():
    # The length-seven affine truth tables have disjoint balls
    # of radius one that exhaust all choices of planes.
    cnt = Counter()
    for c in (0, 1):
        for i in range(8):
            base = [c ^ ((i & j).bit_count() % 2) for j in range(1, 8)]
            for j in range(8):
                cnt[tuple(b ^ (k == j) for k, b in enumerate(base, 1))] += 1
    check(cnt == Counter(product((0, 1), repeat=7)))
    print("orientations", len(cnt))


def permute(A, g):
    return tuple(sorted(g[x] for x in A))


def permutations_of_pairs(T):
    # Find stabilizing permutations directly among all 8! possibilities.
    base = [g for g in permutations(range(8)) if all(permute(A, g) in T for A in T)]
    flips = [a for a in product((0, 1), repeat=8) if all(sum(a[x] for x in S) % 2 == 0 for S in T)]
    return [
        tuple(2 * g[x // 2] + ((x % 2) ^ f[x // 2]) for x in range(16)) for g in base for f in flips
    ]


def rows(t):
    T = planes((t,) + (1 - t,) * 6)
    S = [
        s
        for s in combinations(range(16), 4)
        if reduce(xor, s) == 1 and tuple(x // 2 for x in s) in T
    ]
    check(len(S) == 56)
    actions = permutations_of_pairs(T)
    check(len(actions) == 384)
    check(all({permute(s, g) for s in S} == set(S) for g in actions))
    # Work with signed vectors throughout. The first is positive,
    # and columns outside it can be flipped to make the second positive there.
    W = np.zeros((896, 16), dtype=np.int16)
    W[np.arange(896)[:, None], np.repeat(S, 16, axis=0)] = np.tile(
        np.array(list(product((1, -1), repeat=4))), (56, 1)
    )
    seen = set()
    for i, a in enumerate(S):
        x = W[i * 16]
        for j, b in enumerate(S):
            for y in W[j * 16 : j * 16 + 16]:
                dot = int(x @ y)
                if dot >= 0 or (y[x == 0] < 0).any():
                    continue
                q = tuple(map(int, np.flatnonzero(y < 0)))
                if (a, b, q) in seen:
                    continue
                for g in actions:
                    u, v, w = [permute(s, g) for s in (a, b, q)]
                    seen.add((u, v, w))
                    seen.add((v, u, w))
                keep = (W @ x >= dot) & (W @ x <= 0) & (W @ y >= dot) & (W @ y <= 0)
                V = W[keep]
                m = V @ V.T
                mask = lambda s: sum(1 << r for r in s)
                yield t, dot, mask(a), mask(b), mask(q), (m >= dot) & (m <= 0)


def solve(item):
    t, dot, a, b, q, m = item
    data = str(len(m)) + "\n" + (m.astype(np.uint8) + 48).tobytes().decode() + "\n"
    sol = run([argv[1]], input=data, capture_output=True, check=True, text=True)
    n, yes, nodes = map(int, sol.stdout.split())
    check(n == len(m) and yes == 0 and nodes > 0)
    return t, a, b, q, dot, n, nodes


if __name__ == "__main__":
    orientation_counts()
    with ThreadPoolExecutor(max_workers=int(argv[2]) if len(argv) > 2 else 1) as pool:
        result = list(pool.map(solve, [item for t in (0, 1) for item in rows(t)]))
    for k, line in enumerate(result):
        print(k, *line)
    print("verified", len(result))
