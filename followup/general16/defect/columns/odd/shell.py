"""Two-shell table. Use exact linear algebra and Sturm counts."""

import json, sys
from pathlib import Path
from math import prod

here = Path(__file__).resolve().parent
ann = here.parents[3] / "solo16/annulus"
sys.path.insert(0, str(ann / "segments"))
from local import reconstruct, sturm, x, Q


def check(tab, small=False):
    (f, g, h), (u, v, w) = reconstruct(tab)
    v1 = 4320 * u + 61440 * v
    v2 = 4320 * v + 61440 * w
    p = f(-4)
    q = 2 * v1 - f(4) - p
    assert 2 * v2 - h(6) == 1
    s = 4320 * (f(4) + p - v1) + 61440 * (h(6) - v2)
    if small:
        assert q < -Q(9, 10) and s < Q(3365, 100) and p > -Q(26, 10)
        values = [19399, -133013, -454608, -1047568]
    else:
        assert q < Q(1931, 1000) and s < 125 and p > -Q(404, 1000)
        values = [16731, -92319, -258290, -390345]
    print("q, s, p rounded down, millionths", *((10**6 * z).floor() for z in [q, s, p]))
    for k, b in zip([3, 5, 6, 7], values, strict=True):
        assert f(-Q(k, 2)) < Q(b, 10**6)
    a, b = divmod(-g, -x * (x + 1) ** 2 * (x + 2) ** 2 * (x + 3) ** 2)
    assert not b and Q(4899, 1000) ** 2 > 24
    sturm(a, -Q(4899, 1000), 0)
    a, b = divmod(-h, (1 - x) * (x + 6) * prod((x + j) ** 2 for j in range(5)))
    assert not b
    sturm(a, -6, 1)


if __name__ == "__main__":
    assert __debug__
    check(json.loads((here / "shell.json").read_text()))
    check(json.loads((ann / "segments/joint.json").read_text()), True)
