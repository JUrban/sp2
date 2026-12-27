"""A second perspective on the cost of the angle windows. Standard library only."""

import json
from weights_cross import here, D, R, sign, at, plus, scale, zonal


def windows():
    rows = D.values("""
1 1.971 0
1.005 1.98 1
1.01 1.99 3
1.0165 2 0
1.005 1.995 24
""")
    data = json.loads((here / "windows.json").read_text())
    assert len(data) == len(rows)
    for (a, b, m), v in zip(rows, data):
        h = [R(x, 10**6) for x in v]
        assert len(h) == 8 and min(h) >= 0 and h[0] <= R(".009")
        y = plus(
            [h[0]], *(scale((-1) ** (k + 1) * v, zonal(16, k, 4)) for k, v in enumerate(h) if k > 0)
        )
        assert min(at(y, i) for i in [-2, -1, 0]) > 0
        sign(y, 1, 4, True)
        if b < 2:
            sign(plus(y, [-R("10.6"), R("5.3")]), b, 2, True)
        if a > 1:
            sign(plus(y, [R("2.6"), -R("2.6")]), 1, a, True)
        assert sum(h) + 4319 * h[0] < 45 - m
    assert 1 > R("3.34") * R(".009")
    print("All five windows passed")


if __name__ == "__main__":
    windows()
