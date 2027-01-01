"""Exact conditional score in four antipodal line laws and in a new refit."""

from fractions import Fraction as F
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import rowcheck
import cone

if not __debug__:
    raise RuntimeError("Enable assertions")


def statistics(Q, n):
    conditioning = sum(w for t, w in Q.items() if t[:3] == (-1, 2, 4))
    weight = sum(i * Q[-1, 2, 4, 4, 4, j] for i, j in [(2, 1), (1, 2), (2, 4)])
    score = F((n - 3) * weight, conditioning)
    contacts = F((n - 1) * sum(v for t, v in Q.items() if abs(t[0]) == 4), sum(Q.values()))
    print("lines", n, "score", score, round(float(score), 8), "contacts", round(float(contacts), 8))
    return score, contacts


def main():
    delta = F(1, 10**5)
    assert (8 - 2 * delta) ** 2 > (14 + 2 * delta) * 36 / 8
    assert (1 - 15 * delta) ** 2 > 8 * 8 * 18 * delta
    for p in [
        "../../both2500.json",
        "../fitted.json",
        "../sgw14.json",
        "../sgw16.json",
        "plus.json",
    ]:
        print(p)
        data = rowcheck.read(p)
        n, den, t, Q = data
        assert (n, den) == (2500, 8)
        x, y = statistics(Q, 2500)
        u, v = statistics(Q, 2160)
        assert v > 280 and y > 320
        assert u < 6
        if p == "plus.json":
            assert x < 6
            C, R, E = rowcheck.info(rowcheck.part(data), 2500)
            assert C <= R
            assert cone.verify(p)
        else:
            assert x > 6
    print("PASS conditional seven-point tests and partial checks on the refit")


if __name__ == "__main__":
    main()
