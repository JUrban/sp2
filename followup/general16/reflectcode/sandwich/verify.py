"""Verify the linear code inclusions on all extended representatives. Standard Python."""

import bz2
from collections import Counter
import hashlib
from pathlib import Path
import sys


def check(C, rows):
    assert len(C) == len(set(C)) == 2048 and 0 in C
    assert min(C) == 0 and max(C) < 65536
    assert all(x.bit_count() % 2 == 0 for x in C)
    # Puncturing gives disjoint Hamming balls covering the entire cube.
    cells = bytearray(32768)
    moves = [0] + [1 << i for i in range(15)]
    for x in C:
        for i in moves:
            s = (x & 32767) ^ i
            assert not cells[s]
            cells[s] = 1
    assert all(cells)
    # Compute the actual period group. A period must take zero to a word.
    present = bytearray(65536)
    for x in C:
        present[x] = 1
    ker = [p for p in C if all(present[x ^ p] for x in C)]
    assert len(ker).bit_count() == 1
    # The kernel of these five checks is an even linear perfect code.
    assert len(rows) == 5 and min(rows) > 0 and max(rows) < 65536
    dual = {0}
    for r in rows:
        dual |= {v ^ r for v in dual}
    assert len(dual) == 32 and 65535 in dual
    assert all(x.bit_count() == 8 for x in dual - {0, 65535})
    columns = {tuple((r >> i) & 1 for r in rows) for i in range(16)}
    assert len(columns) == 16
    assert all((p & r).bit_count() % 2 == 0 for p in ker for r in rows)
    # Its containment in the word span is equivalent to reverse containment
    # of the spaces of parity checks. Intersect by one equation at a time.
    annihilator = list(range(65536))
    for x in C:
        annihilator = [a for a in annihilator if (a & x).bit_count() % 2 == 0]
    assert set(annihilator) <= dual and len(annihilator).bit_count() == 1
    return 17 - len(annihilator).bit_length(), len(ker).bit_length() - 1


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    source = Path(sys.argv[1])
    codehash = hashlib.sha256(source.read_bytes()).hexdigest()
    assert codehash == "a68eeeb9b9dced1c7c257ebd596311163c54070e46d51b0abf84dfff563035e0"
    print("Source", codehash)
    cert = Path(__file__).with_name("checks.txt")
    print("Checks", hashlib.sha256(cert.read_bytes()).hexdigest())
    hist = Counter()
    with bz2.open(source) as f, cert.open() as g:
        for line, row in zip(f, g, strict=True):
            hist[check([int(x, 16) for x in line.split()], [int(x, 16) for x in row.split()])] += 1
    print("Rank  kernel dimension  representatives")
    for (d, k), num in sorted(hist.items()):
        print(d, k, num)
    assert sum(hist.values()) == 2165
    print("All 2165 inclusions passed.")
