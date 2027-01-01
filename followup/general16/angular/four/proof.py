"""Main theorem, one pass with no external packages."""

from integral import read, verify
from paired import check
from variance import risk

if not __debug__:
    raise RuntimeError("Enable assertions")
examples = [
    ("mark6100.json", 6100, 2, 0),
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
    check(path, D + int(reject), reject, total=16 if path.startswith("compare") else None)
print("All comparisons verified", flush=True)
