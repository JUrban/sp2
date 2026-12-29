"""Verify the finite frame calculation of Sections 2 and 4, using coordinates of 2G."""

from collections import defaultdict
from functools import reduce
from itertools import combinations, product
from operator import xor


def parity(a, b):
    return (a & b).bit_count() % 2


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def shell():
    frames = defaultdict(set)
    for i, j in combinations(range(16), 2):
        for e, f in product((-2, 2), repeat=2):
            x = [0] * 16
            x[i], x[j] = e, f
            frames[0, i ^ j].add(tuple(x))
    for a in range(1, 16):
        for c in (0, 1):
            plane = [i for i in range(16) if parity(a, i) == c]
            assert len(plane) == 8
            for signs in product((-1, 1), repeat=8):
                if signs.count(-1) % 2:
                    continue
                x = [0] * 16
                for i, value in zip(plane, signs):
                    x[i] = value
                b = reduce(xor, (i for i, value in enumerate(x) if value < 0), 0)
                frames[a, b].add(tuple(x))
    return frames


def check():
    frames = shell()
    assert len(frames) == 135
    assert len(set.union(*frames.values())) == 4320
    axes = {}
    for (a, b), frame in sorted(frames.items()):
        assert (a, b) != (0, 0) and not parity(a, b)
        assert len(frame) == 32
        lines = []
        for x in sorted(frame):
            opposite = tuple(-i for i in x)
            assert dot(x, x) == 8 and opposite in frame
            if x < opposite:
                lines.append(x)
        assert len(lines) == 16
        assert all(dot(x, y) == 0 for x, y in combinations(lines, 2))
        axes[a, b] = lines
    print(len(axes), "frames with 16 orthogonal axes")
    count = 0
    for (a, b), (c, d) in combinations(sorted(frames), 2):
        if not parity(a ^ c, b ^ d):
            continue
        count += 1
        # The coordinates in the first frame have denominator four.
        # Multiplying by four gives (2v_i).(2w)/2.
        signs = set()
        for w in axes[c, d]:
            raw = [dot(x, w) for x in axes[a, b]]
            assert set(raw) <= {-2, 2}
            signs.add(tuple(t // 2 for t in raw))
            signs.add(tuple(-t // 2 for t in raw))
        assert len(signs) == 32
        first = min(signs)
        residues = {tuple((u - v) % 4 for u, v in zip(vec, first)) for vec in signs}
        assert len(residues) == 32
    assert count == 4320
    print(count, "unordered pairs of odd difference, each giving 32 different residues")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    check()
