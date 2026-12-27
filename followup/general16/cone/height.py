"""Two marked directions with a larger interval of allowed products."""

import json
from pathlib import Path
import sys

home = Path(__file__).resolve().parent
sys.path.insert(0, str(home.parents[1] / "solo16/annulus/partners"))
target = home / "planes.json"

# X in hundredths, H in units. Last entry is followed by the cutoff 3.91.
table = [
    (325, 5),
    (328, 8),
    (330, 12),
    (332, 18),
    (334, 25),
    (336, 35),
    (338, 42),
    (340, 55),
    (342, 70),
    (344, 90),
    (346, 110),
    (348, 130),
    (350, 155),
    (352, 190),
    (354, 235),
    (356, 275),
    (358, 340),
    (360, 400),
    (362, 460),
    (365, 500),
    (370, 700),
    (375, 700),
    (380, 700),
    (385, 700),
    (390, 700),
]


def intervals():
    for (x, H), (y, _) in zip(table, table[1:] + [(391, 700)]):
        yield (400 - y, 400 - x, H)


def search():
    import numpy as np
    import find_projections as f

    f.gap = 0.125
    data = []
    for a, b in [(0, 0.25), (0.25, 0.43)]:
        row, v = f.tiny(a, b, N=3900, w=241, tol=0.001, pr=True)
        data.append(row)
    for l, h, H in intervals():
        row, v = f.poly(h * 0.02, l * 0.02, N=3900, w=321, tol=0.0002)
        print(h, l, round(v, 5), H, flush=True)
        data.append(row)
    return np.rint(np.array(data) * 1e10).astype(int).tolist()


def verify(data, primary):
    if primary:
        import heights as h

        R = h.Q
        h.cut = R(15, 8)
        close, ordinary = h.close, h.ordinary
    else:
        import heights_cross as h

        R = h.R
        h.c = R(15, 8)
        close, ordinary = h.short, h.longer
    h.N = 3900
    assert len(data) == 2 + len(table) and all(
        len(r) == 16 and all(type(z) is int for z in r) for r in data
    )
    assert all(x < y and a <= b for (x, a), (y, b) in zip(table, table[1:]))
    assert table[-1][1] == 700 and R(43, 100) ** 2 > 8 - R(391, 50)
    rows = [[R(z, 10**10) for z in r] for r in data]
    close(rows[0], R(0), R(1, 4))
    close(rows[1], R(1, 4), R(43, 100))
    for row, (l, r, H) in zip(rows[2:], intervals()):
        ordinary(row, R(l, 50), R(r, 50), R(H))
    print("All projected height checks passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    if sys.argv[1:] == ["--search"]:
        print("Reproduced table", search() == json.loads(target.read_text()))
    elif sys.argv[1:] in ([], ["--primary"]):
        verify(json.loads(target.read_text()), bool(sys.argv[1:]))
    else:
        raise ValueError("Options are --search and --primary")
