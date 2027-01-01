"""Main theorem, one pass with no external packages."""

from integral import read, verify
from paired import check
from variance import risk

if not __debug__:
    raise RuntimeError("Enable assertions")
examples = [
    ("mark6100.json", 6100, 2, 0),
    ("ten6300.json", 6300, 1, 10),
    ("twelve5450.json", 5450, 1, 12),
    ("fourteen4800.json", 4800, 1, 14),
    ("joint5750.json", 5750, 2, 14),
    ("joint6050.json", 6050, 2, 14),
    ("fourteen5100.json", 5100, 1, 14),
    ("compareAll7100.json", 7100, 1, 16),
    ("compare7000.json", 7000, 1, 14),
    ("compareAll6800.json", 6800, 1, 16),
    ("compare6800.json", 6800, 1, 14),
    ("compareAll6400.json", 6400, 1, 16),
    ("compare6500.json", 6500, 1, 14),
    ("compare6400.json", 6400, 1, 14),
    ("compare6050.json", 6050, 1, 16),
    ("compare5800.json", 5800, 1, 14),
    ("compare5350.json", 5350, 1, 16),
    ("ten6100.json", 6100, 1, 10),
    ("twelve5100.json", 5100, 1, 12),
    ("compare5500.json", 5500, 1, 14),
    ("s6100.json", 6100, 1, 8),
    ("pass5900.json", 5900, 1, 10),
    ("w5700.json", 5700, 2, 8),
]
for path, N, b, D in examples:
    assert read(path)[0] == N
    print("input", path, "marks", b, "degree", D, flush=True)
    verify(path, marks=b)
    assert not risk(path)
    reject = path in ("s6100.json", "w5700.json")
    check(
        path, D + int(reject), reject, total=16 if path.startswith(("compare", "joint")) else None
    )
print("All comparisons verified", flush=True)
