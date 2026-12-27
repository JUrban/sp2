"""Exact signs for five pairs of windows in squared distance."""

import json
from weights import home, D, Q, x


def verify():
    data = json.loads((home / "windows.json").read_text())
    assert len(data) == 5
    for v, (lo, hi, add) in zip(
        data,
        [
            (10000, 11942, 0),
            (10010, 11960, 1),
            (10020, 11980, 3),
            (10033, 12000, 0),
            (10010, 11990, 24),
        ],
    ):
        assert len(v) == 8 and min(v) >= 0 and v[0] <= 9000
        f = (v[0] - sum(t * z(x / 4) for t, z in zip(v[1:], D.basis(1, 7)[1:]))) / 1000000
        D.sturm(f, -4, -1)
        assert min(f(t) for t in (0, 1, 2)) > 0
        if lo > 10000:
            D.sturm(f + Q(26, 10) * (x + 1), Q(8000 - lo, 2000), -1)
        if hi < 12000:
            D.sturm(f - Q(53, 10) * (2 + x), -2, Q(8000 - hi, 2000))
        cap = Q(4320 * v[0] + sum(v[1:]), 10**6)
        assert cap + add < 45
        print("Open interval", lo, hi, "in thousandths, count", add, "window bound", cap)
    assert Q(334, 100) * Q(9, 1000) < 1


if __name__ == "__main__":
    verify()
