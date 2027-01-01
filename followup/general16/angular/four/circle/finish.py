"""Assemble the trigonometric blocks and certify their positive definiteness."""

import sys
import subprocess
from math import isqrt
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import batch
from batch import pr

if not __debug__:
    raise RuntimeError("Enable assertions")


def finish(data, binary, path, top=999, start=2, slow=False):
    N, B, t, Q = data
    assert start == 2
    bs, C, H = pr.head(data, cut=999, top=top, start=start)
    words = N * (N - 1) * sum(Q.values())
    assert sum(H.values()) == sum(Q.values())
    assert all(sum(J.values()) <= words for J in C.values())
    # The constant block has no orientation variables.
    E = [[sum(C[min(i, j), max(i, j)].values()) for j in range(len(t))] for i in range(len(t))]
    assert sum(map(sum, E)) == words
    print("constant pivot", pr.integral.schur(E), flush=True)
    total = 0
    with subprocess.Popen([binary], stdin=subprocess.PIPE, text=True, bufsize=1 << 20) as sub:
        for p, q, groups, A in batch.matrices(path, bs, C, t, start):
            S = pr.rt.diagonal(p, q)
            r = []
            for i, G in enumerate(groups):
                for m in G:
                    w = S[(p - q - m) // 2] * H[i]
                    r.append(isqrt((w.numerator << 80) // w.denominator))
            n = len(A)
            assert len(r) == n and min(r) ** 2 > 4 * words
            # A is twice a sum in units 2^-120, symmetrized on equal types.
            # At most 4*words absolute integer error per entry.
            # Congruence by diag(1/r_i) and rounding toward minus infinity
            # give error <2. Subtract 2n on each diagonal.
            print(p, q, n, file=sub.stdin)
            L = []
            for i in range(n):
                b = [A[i][j] // (r[i] * r[j]) for j in range(i + 1)]
                b[i] -= 2 * n
                assert min(b) >= -(2**63) and max(b) < 2**63
                print(*b, file=sub.stdin)
                if slow:
                    L.append(b)
            if slow:
                for i in range(n):
                    L[i] += [L[j][i] for j in range(i + 1, n)]
                pr.integral.schur(L)
            total += 1
        print(-1, file=sub.stdin)
        sub.stdin.close()
        assert sub.wait() == 0
    print("PASS", total, "positive nonconstant blocks", flush=True)


if __name__ == "__main__":
    finish(pr.read(sys.argv[1]), sys.argv[2], Path(sys.argv[3]), *map(int, sys.argv[4:]))
