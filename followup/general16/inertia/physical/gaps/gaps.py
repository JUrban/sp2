"""An exact positive Fourier pair with extra mass on both sides of the peak."""

from pathlib import Path
import sys

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / "levels"))
from waves import Q, R, ctx, ball, q, r, wide
from deform import counts, check


def pair():
    a, b = check.read()
    changes = [Q(int(t), 10**50) for t in (here / "adjust.txt").read_text().split()]
    assert len(changes) == 12
    c = [
        (Q(s) / Q("9.5"), Q(m))
        for s, m in [("2", ".170422"), ("2.1", "1.188018"), ("2.4", "2.843420"), ("2.6", ".501579")]
    ]
    c.extend((x, w + changes[j]) if j < 12 else (x, w) for j, (x, w) in enumerate(b))
    assert len(c) == 144 and all(0 < x <= check.Z and w > 0 for x, w in c)
    assert sum(w for x, w in c) < 4 * 10**12
    assert sum(w for x, w in a if x == 1) == 6800
    print("relative changes below", float(max(abs(t) / w for (x, w), t in zip(b, changes))))
    assert max(abs(t) / w for (x, w), t in zip(b, changes)) < Q(".007")
    return a, sorted(c)


def verify():
    a, b = pair()
    U, V = check.finite(a, b)
    ctx.prec = 1024
    h = list(counts.coefficients(b, V))
    for k, j in [(Q(1, 8), 7040), (Q(3, 20), 7045), (Q(1, 5), 7070)]:
        m = [counts.count(a, h, k, p) for p in (1, 2, 3)]
        f = (90 * m[0] - 26 * m[1] - m[2]) / 63
        assert m[0] < f < j
        print(k, "linear", m[0].str(12), "cubic", f.str(12))
    check.exterior(a, U, False)
    check.exterior(b, V, True)


if __name__ == "__main__":
    assert __debug__
    verify()
    print("PASS")
