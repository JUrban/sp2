"""Second check of the new endpoint charges. Standard library only."""

import sys, json
from functools import cache
from pathlib import Path
from fractions import Fraction as R

home = Path(__file__).resolve().parent
sys.path.insert(0, str(home.parent / "wide"))
from ends_cross import area, rect, rows, upper, units, positive
from cross import mul, plus, scale, zonal, at, sign


def angular():
    C1 = json.loads((home.parent / "segments/caps.json").read_text())[0]
    C2 = json.loads((home.parent / "paired/count.json").read_text())
    tab = json.loads((home / "caps.json").read_text())
    for a, data, w, k, l in [
        (6, C1, tab[0], R(".005"), R(".194")),
        (8, C2, tab[1], R(".00029"), R(".127")),
    ]:
        assert (
            len(w) == len(data)
            and data[0] == 10000
            and all(c > 0 or t == 0 for c, t in zip(data, w))
        )
        f = plus(*(scale(R(t, 10**7), zonal(16, j, 4 * a, True)) for j, t in enumerate(w)))
        norm = sum(
            R(t * t * (4 * a if j % 2 else 1), c * 10**10)
            for j, (t, c) in enumerate(zip(w, data))
            if c
        )
        limit = l * 4320 * 10000 / (k * sum(data)) - R(w[0], 10**7)
        assert limit > 0 and limit**2 > norm
        bound = R("4.89898") if a == 6 else R("5.656855")
        assert bound**2 > 4 * a
        sign(f, -bound, R(a - 6, 2), True)
        assert min(at(f, i) for i in [a // 2 - 2, a // 2 - 1, a // 2]) > 0
        # Compose with t=(a+4-b)/2 on each slab of b and compare directly.
        h = 0
        for i in range(96):
            s = 10 + R(i, 16)
            y = [R(a + 4, 2) - s / 2, -R(1, 2)]
            z = [s + 4 - a, R(1)]
            ff = [R(0)]
            for coeff in f[::-1]:
                ff = plus(mul(ff, y), [coeff * k * 10**12])
            for j, (c, d) in enumerate(zip(rows[i], rows[i + 1])):
                ff = plus(ff, scale(R(-1, 64**j), mul([c, 16 * (d - c)], *([z] * (2 * j)))))
            h += positive(ff, R(0), R(1, 16))
        print("Angular bound", a, "on", h, "intervals")


@cache
def on(l, h, L):
    return int(R(".232") * area(R(l, L), R(h, L), R("3.17")))


@cache
def off(l, h, L):
    return int(
        sum(
            R(c) * area(R(l, L), R(h, L), R(r))
            for c, r in [(".018", "1.35"), (".70", "2.20"), (".052", "2.78")]
        )
    )


def verify(a, b, l, h, L, mode, dep=0):
    if mode == 1:
        if h < a:
            return 0
        value = max(0, rect(a, b, l, h, L)) + 2 * max(0, rect(l, h, a, b, L))
        target = on(a, b, L)
    elif mode == 0:
        value = upper([(i, j) for i in [a, b] for j in [l, h]], [0], L)
        target = on(a, b, L)
    else:
        if l > b:
            return 0
        if a + 4 * L - h > 0 and (a + 4 * L - h) ** 2 > 16 * a * L:
            return 0
        value = rect(a, b, l, h, L)
        target = on(a, b, L) + off(l, h, L)
    if value < target:
        return 1
    assert dep < 30, (a, b, l, h, L, mode, value, target)
    args = (2 * L, mode, dep + 1)
    if b - a > h - l:
        return verify(2 * a, a + b, 2 * l, 2 * h, *args) + verify(a + b, 2 * b, 2 * l, 2 * h, *args)
    return verify(2 * a, 2 * b, 2 * l, l + h, *args) + verify(2 * a, 2 * b, l + h, 2 * h, *args)


def blichfeldt():
    u = sum(verify(i, i + 1, j, j + 1, 16, 1) for i in range(160, 256) for j in range(i, 256))
    print("Both low sites on", u, "boxes")
    v = sum(verify(i, i + 1, j, j + 1, 16, 0) for i in range(160, 256) for j in range(64))
    print("One site at inside slopes on", v, "boxes")
    w = sum(
        verify(i, i + 5, max(j, 108), min(j + 40, i + 5), 80, 2)
        for i in range(800, 1280, 5)
        for j in range(80, i + 5, 40)
    )
    print("Outside slopes on", w, "boxes")


if __name__ == "__main__":
    blichfeldt()
    angular()
