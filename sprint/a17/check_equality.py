"""Equality check for projected heights in line14.md."""
from itertools import combinations_with_replacement
from check_line14 import np, I, EDGES, CUTS, weights, WEAK, STRONG


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so assertions are active")
    heights = np.array([(0,) + row + (20,)
                        for row in combinations_with_replacement(range(21), 3)
                        if row.count(0)+row.count(20) <= 1], dtype=I)
    assert len(heights) == 1710
    dist = np.column_stack([heights[:, j]-heights[:, i] for i, j in EDGES])
    for bank in (WEAK, STRONG):
        W = weights(bank)
        for w in W:
            graph = {e for e, value in zip(EDGES, w) if value > 0}
            if len(graph) == 6 and w.max() == 1:
                assert len(set().union(*graph)) == 4
                continue
            seen = {0}
            for _ in range(4):
                for i, j in graph:
                    if i in seen or j in seen:
                        seen.update((i, j))
            assert len(seen) == 5
        targets = 400 * CUTS @ W.T
        cost = (dist**2) @ W.T
        valid = (((dist > 12) & (dist < 20)).astype(I) @ W.T == 0)
        tied = np.zeros(len(heights), dtype=bool)
        for target in targets:
            tied |= ((target == cost) & valid).any(axis=1)
        assert heights[tied].tolist() == [[0, 0, 10, 10, 20], [0, 10, 10, 20, 20]]
        for x, scores in zip(heights[tied], cost[tied]):
            repeated = 0 if x[1] == 0 else 20
            cut = np.array([int((x[i] == repeated) != (x[j] == repeated))
                            for i, j in EDGES], dtype=I)
            assert np.all(400 * cut @ W.T > scores)
        print("Weights", len(W), "height lists", len(heights), "ties resolved", sum(tied))


if __name__ == "__main__":
    main()
