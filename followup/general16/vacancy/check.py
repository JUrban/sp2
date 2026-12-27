"""Rebuild the discrete histograms and prove the vacancy estimates."""

from fractions import Fraction as Q
import math
from pathlib import Path
import subprocess
import tempfile


def tails():
    with tempfile.TemporaryDirectory() as dest:
        exe = Path(dest) / "tail"
        code = Path(__file__).with_name("tail.cc")
        subprocess.run(
            ["g++", "-std=c++17", "-O3", "-Wall", "-Wextra", code, "-o", exe], check=True
        )
        tables = subprocess.check_output([exe], text=True)
    rows = {}
    for line in tables.splitlines():
        n, p, q, *w = map(int, line.split())
        assert len(w) == 1217 and min(w) >= 0 and sum(w) == 64**n
        rows[n, p, q] = w
    assert len(rows) == 8
    for n in (16, 8):
        assert rows[n, 0, 1] == rows[n, 1, 0]
        w = [sum(col) for col in zip(*(rows[n, p, q] for p in (0, 1) for q in (0, 1)))]
        cut = 4 * 64 * 31 // 20
        if n == 16:
            a = sum(w[cut + 1 :])
            b = sum(w)
        else:
            a = sum(v * sum(w[max(0, cut + 1 - i) :]) for i, v in enumerate(w))
            b = sum(w) ** 2
        print("D16+" if n == 16 else "E8 + E8", a, "/", b)
        assert Q(a, b) < Q(1, 100)


def comparisons():
    # Bound exp(31/5) by 32 terms plus a geometric upper tail.
    t = Q(31, 5)
    upper = sum(t**i / math.factorial(i) for i in range(32))
    upper += (t**32 / math.factorial(32)) / (1 - t / 33)
    assert (Q(22, 7) / 4) ** 8 * upper < 80
    assert Q(1, 2) + Q(11, 20) * Q(2, 5) == Q(18, 25)
    assert Q(22, 7) ** 8 / math.factorial(8) / 480 < Q(1, 2000)
    surplus = []
    for k in range(1, 32):
        if k <= 15:
            lower = (1 - Q(11, 20) ** ((k + 1) // 2) - Q(1, 100)) / 2
        else:
            lower = 1 - Q(1, 100) - 80 * Q(18, 25) ** k
        surplus.append(lower - Q(32 - k, 2000) - Q(k, 32))
    assert min(surplus) > Q(1, 100)
    print("Least certified surplus", min(surplus), "at", 1 + surplus.index(min(surplus)))
    print("PASS")


if __name__ == "__main__":
    assert __debug__
    tails()
    comparisons()
