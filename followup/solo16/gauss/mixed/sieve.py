"""Audit every determinant below 512 and compare the manifest to the printed table.
Assumes the structural lemmas from gap.pdf. The bound calculations are separate."""

import sys
from pathlib import Path
from collections import Counter
import subprocess
from table import rows


def need(ok, *where):
    if not ok:
        raise ArithmeticError(*where)


def printed():
    file = Path(__file__).with_name("gap.pdf")
    body = (
        subprocess.check_output(["pdftotext", "-layout", str(file), "-"]).decode().replace("−", "-")
    )
    printed = [line.split() for line in body.splitlines() if line.strip()]
    for row in rows:
        need(printed.count(row.split()) == 1, "PDF table mismatch", row)
    print("All", len(rows), "printed rows match exactly.")


def binary(d):
    # Alternating form modulo two. Yield (nullity, usable gain).
    if d % 2:
        if d % 4 == 1:
            yield 0, (0 if d % 8 == 1 else 2)
        return
    for r in range(2, 17, 2):
        if d % (1 << r):
            break
        if d // (1 << r) % 4 in (0, 1):
            yield r, 0
        yield r, 1


def ternary(d):
    if d % 3:
        yield (1 if d % 3 == 1 else -1)
    else:
        for i in range(1, 17):
            if d % 3**i:
                break
            yield 1 + i
            yield -1 - i


bounds = {name: tuple(map(int, values)) for name, *values in map(str.split, rows)}
uses = Counter()


def eliminate(n, d, r, a, b, c=0, layers=(), denominator=1):
    for name, (dim, null, gain, tern, p, start, cap, k, target) in bounds.items():
        if (n, r) != (dim, null) or b > cap or a < gain or d > target * denominator:
            continue
        if tern and tern != c:
            continue
        if p and not ((p, start) in layers or (p == 3 and start == -2 and abs(c) >= 2)):
            continue
        uses[name] += 1
        return True
    return False


def double(d):
    for r, a in binary(d):
        # If all root lines are orthogonal, k is the dimension of their glue code.
        choices = [
            m
            for m in range(17)
            for k in range(m + 1)
            if 2 * m - 16 - r <= 2 * k <= m
            and (16 - m) * 2**k <= 16
            and (m < 16 or d == 2 ** (16 - 2 * k))
        ]
        b = 2 * max(choices)
        for c in ternary(d):
            need(eliminate(16, d, r, a, b, c), "binary extension", d, r, a, b, c)


def triple(d):
    # Index three preserves nullity and binary gain.
    roots = [
        2 * (3 * i + j)
        for i in range(9)
        for j in range(17)
        if 2 * i + j <= 16 and (2 * i + j < 16 or (3**i * 2**j) % d == 0)
    ]
    for c in ternary(d):
        need(eliminate(16, d, 2, 1, max(roots), c), "ternary extension", d, c)


def run():
    for d in range(65, 128):
        double(d)
    print("All index-two extensions eliminated.")
    tripled = set()
    for d in range(257, 512):
        if d % 16 == 0:
            continue  # There is an even index-two extension.
        for r, a in binary(d):
            need(r in (0, 2), "binary radical", r)
            layers = []
            if (r, a) == (2, 0):
                if d % 32 != 20:
                    continue  # Positive Walsh sum, no even index-two extension.
                need(eliminate(15, d, 1, 0, 0), "section by norm one", d)
                layers.append((2, 9))
            for c in ternary(d):
                if eliminate(16, d, r, a, 0, c, layers):
                    continue
                need(abs(c) == 2, "unresolved ternary nullity", d, r, a, c)
                # Exactly one radical dimension at three.
                if d % 9 == 0:
                    need((r, a) == (2, 1), "extension assumption", d, r, a)
                    triple(d // 9)
                    tripled.add(d)
                    continue
                residue = (1 if c > 0 else -1) * (d // 3) % 3
                if residue == 1:
                    start = 4
                else:
                    need(r == 2, "section assumption", d, r)
                    for j in (1, 3):
                        need(
                            eliminate(15, 2 * d, j, 0, 0, denominator=3),
                            "section by norm 2/3",
                            d,
                            j,
                        )
                    start = 8
                need(eliminate(16, d, r, a, 0, c, [(3, start)]), "unresolved", d, r, a, c, start)
    print("Index-three extension used at", sorted(tripled))
    print("All Gram determinants 257 through 511 eliminated.")
    print("Tests used", len(uses), "of", len(rows))
    print("Determinant 512 remains. Attainment is proved by construction.")


if __name__ == "__main__":
    run()
    if "--pdf" in sys.argv[1:]:
        printed()
