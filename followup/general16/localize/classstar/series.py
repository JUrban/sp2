"""Initial theta coefficients at four probes, by signed coordinate enumeration."""

from collections import Counter

if not __debug__:
    raise RuntimeError("Enable assertions")


def counts(shift, limit=5):
    """Use doubled integer coordinates. The lift before shifting is H or h+H."""
    out = Counter()
    for a in range(2):
        paths = {(0, 0, 0): 1}
        for i, v in enumerate(shift):
            new = Counter()
            for (s, p, b), n in paths.items():
                for x in range(-4, 5):
                    if (x - a - v) % 2 or s + x * x > 4 * limit:
                        continue
                    odd = ((x - a - v) // 2) % 2
                    new[s + x * x, p ^ odd, b ^ (i * odd)] += n
            paths = new
        for (s, p, b), n in paths.items():
            if p == b == 0:
                assert s % 4 == 0
                out[s // 4] += n
    return tuple(out[j] for j in range(limit + 1))


probes = (
    [0] * 16,
    [2] + [0] * 15,
    [2, 2] + [0] * 14,
    [-1] + [1] * 7 + [2] + [0] * 7,
)
initial = list(map(counts, probes))
print(initial)
assert initial == [
    (1, 0, 0, 0, 4320, 0),
    (0, 2, 0, 280, 2048, 8796),
    (0, 0, 32, 0, 3840, 0),
    (0, 0, 0, 512, 0, 18432),
]
for v in initial:
    assert sum(x * y for x, y in zip((512, 116, 16, 1), v)) == 512
a, b, c, d = initial
print("Auxiliary unit-frequency adjustment at shells through five")
f = (1, 0, 0, 0, 480, 0)
print([(16 * (x - y) + 15 * z) * 16 // 480 for x, y, z in zip(f, a, d)])
