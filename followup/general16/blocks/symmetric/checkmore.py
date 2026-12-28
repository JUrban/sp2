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
                if extra and b == 12:
                    assert a & 1
    assert len(M) == 26
    print("Independent Walsh test for 26 partitions passed.")


if __name__ == "__main__":
    check()
