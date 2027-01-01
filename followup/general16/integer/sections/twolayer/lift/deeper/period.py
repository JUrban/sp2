"""A pair of squares left over in the exact proof."""

from verify import tuples, determinant_test
import json, lzma, sys


def main(data, constant, den=5000000):
    O = ((), (), (), (0,) * 8)
    S = ((), (2,), (), (0,) * 6 + (2,))
    T = ((), (2,), ((0, 2),), (0,) * 5)
    found = []
    for base, K, h in data:
        for i, p in enumerate(tuples(base)):
            for b, w in [(S, 1), (T, 21)]:
                if p not in [(O, b), (b, O)]:
                    continue
                for l, c in enumerate(zip(*K)):
                    if c != tuple(int(j == i) for j in range(len(base))):
                        continue
                    n = len(c)
                    H = [[0] * len(K[0]) for _ in K[0]]
                    for j, r in enumerate(H):
                        for k in range(j + 1):
                            r[k] = h[j * (j + 1) // 2 + k] * den * 196
                    H[l][l] -= w * constant
                    determinant_test(H)
                    print("reserved", w, "times", constant, "/", den * 196)
                    found.append(w)
    assert sorted(found) == [1, 21]
    print("verified period price", 1, "/", den)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    from verify import verify

    with lzma.open(sys.argv[1] if len(sys.argv) > 1 else "sharp.json.xz", "rt") as f:
        data = json.load(f)
    C = verify(data)
    main(data, C[((0,) * 8,) * 2], int(sys.argv[2]) if len(sys.argv) > 2 else 5000000)
