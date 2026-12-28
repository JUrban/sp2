"""Verify the other 26 sharp size bounds, including the zero patterns at equality."""

from pairs4 import *


def verify_other():
    cases = json.loads((root / "splits.json").read_text())
    all4 = {v for v in combinations_with_replacement(range(1, 14), 4) if sum(v) == 16}
    seen = 0
    for blocks, m, Y in cases:
        k = tuple(blocks)
        all4.remove(k)
        assert m == 4096
        V = evaluate(k, Y, m)
        Q = list(product(*(range(n + 2) for n in k)))
        special = k in ((1, 1, 3, 11), (1, 3, 3, 9))
        if special:
            assert Y[Q.index((0, 0, 0, k[3] + 1))] > 0
            x, y, u = (5, 6, 3) if k[1] == 1 else (3, 5, 6)
            allowable = {0, 15, x, y, 15 ^ x, 15 ^ y, u}
        masks = set()
        for v, q in zip(V, Q):
            flips = sum(n for i, n in zip(q, k) if i > n)
            ordinary = sum(i for i, n in zip(q, k) if i <= n)
            if flips + 4 * ordinary < 16:
                continue
            assert v <= 0
            if v:
                continue
            mask = sum((i > n) << j for j, (i, n) in enumerate(zip(q, k)))
            masks.add(mask)
            if special:
                assert mask in allowable
                if flips == 12:
                    assert ordinary % 2 == 1
            else:
                assert flips % 4 == 0
        print(k, "constant", Y[0], "masks at allowed zeros", sorted(masks))
        seen += 1
    assert seen == 26 and all4 == {
        (1, 3, 5, 7),
        (1, 3, 4, 8),
        (2, 2, 4, 8),
        (1, 4, 4, 7),
        (2, 4, 4, 6),
        (3, 4, 4, 5),
        (2, 2, 6, 6),
        (4, 4, 4, 4),
    }
    print("All 26 additional four-block tests passed.")


if __name__ == "__main__":
    verify_other()
