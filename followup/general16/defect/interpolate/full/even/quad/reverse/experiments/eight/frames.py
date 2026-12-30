from itertools import permutations, combinations_with_replacement
from functools import lru_cache
import numpy as np
from collections import Counter


@lru_cache(None)
def rows(n=7, half=False):
    vals = [-2, 0, 1, 2, 4] if half else [-2, 0, 2, 4]
    result = []
    for t in combinations_with_replacement(vals, n):
        if sum(t) != 4 or sum(i * i for i in t) > 16:
            continue
        for v in set(permutations(t)):
            result.append(v)
    return sorted(result)


def enum(half, n=7):
    # no 4
    sel = [x for x in rows(n, half) if max(x) < 4]
    if not sel:
        return
    r = np.array(sel, dtype=np.int16)
    m = len(r)
    ii = np.arange(m)
    sub = set()
    for x in sel:
        for t in set(permutations(x)):
            for l in range(n + 1):
                sub.add(t[:l])
    hits = Counter()

    def rec(A, ids, C, eq):
        k = len(A)
        if k == n:
            yield A
            return
        if not len(ids):
            return
        if eq:
            ids = ids[np.min(r[ids][:, np.array(eq) + 1] - r[ids][:, eq], axis=1) >= 0]
        for i in ids:
            x = sel[i]
            cc = [C[j] + (x[j],) for j in range(n)]
            if not all(t in sub for t in cc):
                continue
            if k >= 1:
                y = r[A + [i]]
                H = 16 * np.eye(k + 1) - y @ y.T
                if np.min(np.linalg.eigvalsh(H)) < -1e-8:
                    continue
            hits[k] += 1
            yield from rec(A + [i], ii[i:], cc, [j for j in eq if x[j] == x[j + 1]])

    seen = set()
    for I in rec([], ii, [()] * n, list(range(n - 1))):
        A = r[I]
        # canonicalization by index of smallest possible first row
        if tuple(sorted(A[0])) != min(tuple(sorted(v)) for v in A):
            continue
        first = tuple(sorted(A[0]))

        def canon():
            for v in A:
                if tuple(sorted(v)) != first:
                    continue
                from itertools import product

                for p in product(*(permutations(np.where(v == t)[0]) for t in sorted(set(first)))):
                    yield np.array(sorted(map(tuple, A[:, sum(p, ())])), dtype=np.int16).tobytes()

        key = min(canon())
        if key in seen:
            continue
        seen.add(key)
        yield A
    print("n", n, "counts", hits, "classes", len(seen), flush=True)


if __name__ == "__main__":
    for n in range(2, 8):
        for A in enum(False, n):
            print(
                n,
                "".join(str(int(sum(v < 0))) for v in A),
                "d",
                np.linalg.matrix_rank(16 * np.eye(n) - A @ A.T),
                "neg",
                np.sum(A < 0),
            )
