"""Cases in the class projection argument. Units of squared offset are 1/100."""

from fractions import Fraction as Q
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "rectangles"))
from profiles import pieces, half_pieces, hom, check_one, SCALE


def intervals(d):
    cuts = {
        0: [],
        1: [],
        2: [25, 50, 100, 150, 200, 300],
        3: [20, 35, 40, 50, 65, 80, 100, 125, 150, 200, 300],
        4: [20, 30, 40, 50, 60, 75, 90, 100, 120, 160, 200, 300],
        5: [
            20,
            28,
            34,
            40,
            44,
            47,
            50,
            52,
            55,
            60,
            65,
            68,
            70,
            72,
            75,
            80,
            85,
            90,
            95,
            100,
            110,
            125,
            150,
            180,
            200,
            300,
        ],
        6: [
            20,
            30,
            36,
            40,
            45,
            48,
            50,
            55,
            60,
            65,
            70,
            75,
            80,
            90,
            100,
            110,
            125,
            150,
            180,
            200,
            300,
        ],
        7: [
            20,
            25,
            30,
            35,
            40,
            43,
            45,
            47,
            49,
            50,
            51,
            53,
            56,
            60,
            65,
            70,
            75,
            80,
            85,
            90,
            100,
            110,
            125,
            150,
            200,
            300,
        ],
        8: [
            15,
            20,
            25,
            30,
            35,
            38,
            40,
            42,
            45,
            48,
            50,
            55,
            60,
            65,
            70,
            75,
            80,
            90,
            100,
            120,
            150,
            200,
            300,
        ],
        9: [15, 20, 25, 30, 35, 40, 45, 50, 60, 70, 80, 100, 125, 150, 200, 300],
        10: [15, 20, 25, 30, 35, 40, 45, 50, 60, 70, 80, 100, 125, 150, 200, 300],
        11: [15, 20, 25, 30, 40, 50, 60, 80, 100, 150, 200, 300],
        12: [15, 20, 30, 50, 80, 150, 300],
        13: [20, 50, 100, 300],
    }
    if not d:
        yield Q(4), Q(4), False, 1
        return
    if d == 1:
        for i in range(1, 7):
            yield Q(i, 2), Q(i, 2), False, 2
        return
    if d >= 14:
        yield Q(1, 16), Q(3), False, 4320
        return
    a = Q(1, 16)
    for b in cuts[d]:
        b = Q(b, 100)
        limit = 0
        if d == 2:
            limit = 4 if b in [Q(1, 2), 1, Q(3, 2), 2] else 3
        if d == 3:
            limit = 8 if b in [Q(1, 2), 1] else 7 if b == Q(2, 5) else 6 if b <= 2 else 4
        if d == 4:
            limit = 13 if b == Q(2, 5) else 12 if b <= 1 else 10 if b <= Q(8, 5) else 9
        yield a, b, a > Q(1, 16), limit
        a = b


def tasks():
    for d in range(16):
        for l, r, strict, K in intervals(d):
            p = None if K else (d, False, l, r, strict)
            y = None if d >= 14 else (15 - d, True, 1 / (4 * r), min(Q(3), 1 / (4 * l)), False)
            yield d, l, r, strict, K, p, y


def tests():
    return sorted(set(t for row in tasks() for t in row[-2:] if t))


def types(bounds):
    for d, a, r, _, c, x, y in tasks():
        K = c or bounds[x]
        B = bounds[y] if y else 2
        if d == 2 and K == 4 or d == 3 and K > 6:
            yield d, a, r, 3 if d == 2 else 6, B
        else:
            yield d, a, r, K, B
    for d, a, r, _, c, x, y in tasks():
        if d == 2 and c == 4 or d == 3 and c > 6:
            yield d, r, r, c, bounds[y]


PARAMS = {8: (2100, [100, 70, 0, 0]), 16: (2500, [100, 30, 16, 4])}


def row(z, w):
    d, l, h, K, B = z
    C, R = PARAMS[w]
    i = 0 if d == 0 else 1 if d <= 3 else 2 if d <= 6 else 3
    g = min(Q(R[i], 1000), 1 / (K * l))
    eta = g * K * l
    D = d + eta * (2 - eta)
    return g, C * D / K
