"""Second check of the unequal-block certificate by Walsh characters."""

from auditpair import *


def check():
    M = set()
    for dims, n, Y in json.loads((root / "splits.json").read_text()):
        m = tuple(dims)
        assert m not in M and sum(m) == 16 and min(m) > 0 and tuple(sorted(m)) == m and n == 4096
        M.add(m)
        F = pair(m, Y, n)
        extra = m[-1] in (9, 11) and m[0] == 1 and m[2] == 3
        if extra:
            assert Y[m[3] + 1] > 0
        if m == (2, 2, 2, 10):
            assert Y[11]
            T = np.array(Y, object).reshape(4, 4, 4, 12)
            for x in np.ndindex(T.shape):
                if T[x] > 0:
                    continue
                p, q, r, h = [i if i <= d else 0 for i, d in zip(x, m)]
                if (p, q, r).count(1) >= 2:
                    assert p + q + r + h == 8
        for t in product(*(range(d + 2) for d in m)):
            S = {i for i in range(4) if t[i] > m[i]}
            b = sum(m[i] for i in S)
            a = sum(t[i] for i in range(4) if i not in S)
            if a + b / 4 < 4:
                continue
            assert F[t] <= 0
            if F[t] == 0:
                if b % 4:
                    assert extra and S == ({0, 1} if m[1] == 1 else {1, 2})
                if extra:
                    r = sum(1 << j for j in S)
                    assert r in ({0, 3, 5, 6, 9, 10, 15} if m[1] == 1 else {0, 3, 5, 6, 10, 12, 15})
                if (extra or m == (2, 2, 2, 10)) and b == 12:
                    assert a & 1
    assert len(M) == 26
    print("Independent Walsh test for 26 partitions passed.")


if __name__ == "__main__":
    check()
