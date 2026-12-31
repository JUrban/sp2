"""Independent fixed-point enumeration for the row comparison."""

from itertools import combinations_with_replacement
from pathlib import Path
import runpy

v = runpy.run_path(str(Path(__file__).resolve().parents[3] / "half" / "verify.py"))
S = v["scale"]
prices = v["steps"]
cases = [0, 0]


def cap(k, j):
    if j == 0:
        if k == 3:
            return -(-(2560 * S) // 82)
        b = 5 if k == 5 else 4 if k == 7 else 3 if k <= 13 else 2
    elif j == 1:
        b = 3 if k == 5 else 2 if k in (9, 11, 13) else 1
    else:
        b = 2 if k == 5 and j == 2 else 1
    return -(-(256 * S) // (b * 2**j))


def test(k, b):
    def works(x):
        return 10 * x < b * k * S

    assert works(14 * S)
    for r in range(9):
        R = (2 + r) * S // 2
        for g in range(7):
            for t in range(9):
                U = v["table"](k * k, r, g, t)
                for j in range(t + 1):
                    U[j] = min(U[j], cap(k, g + j))
                if works(U[0] + S * (2 + t) // 2 + R):
                    continue
                for xs in [()] if not g and not t else combinations_with_replacement(prices, t + 1):
                    cases[0] += 1
                    A = U[0]
                    q = 0
                    B = S * (1 + int(g > 0)) // (4 * xs[0]) if xs else 0
                    for i, x in enumerate(xs):
                        q += x * S // 2
                        B += S // (2 * x)
                        if x < 32:
                            A = min(A, max(S * x, U[i + 1] + q))
                    F = max(S, A + B)
                    if works(F + R):
                        continue
                    if not r:
                        assert works(F - (-S * S // F))
                        continue
                    for ys in combinations_with_replacement(prices, r + 1):
                        cases[1] += 1
                        z = F if ys[-1] == 32 else min(F, S * sum(ys) // 2)
                        z += sum(S // (2 * y) for y in ys) + S // (4 * ys[0])
                        assert works(z), (k, r, g, t, xs, ys, z)


def mesh():
    # Fixed mesh of width 1/1000 for the unscaled tests, with outward rounding.
    for i in range(8999, 15600):
        D = 15998 - i
        assert D * i > 6000000 and 4 * D * (i - 8600) > 11000000
        for k, f in zip((3, 5, 7, 9), (11500, 10700, 9700, 9700)):
            c = 2000000 * (k - 1 if k != 9 else k)
            if (i - f) * D * k > c:
                continue
            base = i + (-c // (k * D))
            if k != 9:
                d = D * k - (k - 1) * 1000
                assert d > 0 and base * d > 6000000
                base -= -(-2750000 // d)
                assert base > 8600
                if k != 3:
                    continue
            assert 9 * (D - 2667) * (base - 7463) > 6000000 and D > 2667


if __name__ == "__main__":
    for k in range(3, 25, 2):
        test(k, 115 if k == 3 else 107 if k == 5 else 97 if k <= 9 else 86)
    print("inner and outer lists", *cases)
    mesh()
    print("6601 mesh cells checked")
