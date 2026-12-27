"""Independent arithmetic for charges, using only the standard library."""

from itertools import combinations_with_replacement, product
from math import comb, prod
import json, sys
from pathlib import Path
from local_cross import R, at, solve, zonal
from cross import invert, lin, scale

peer = Path(__file__).resolve().parents[1] / "paired"
sys.path.insert(0, str(peer))
import marked_cross as mc


def shared():
    for t in [-2, -1, 1, 2]:
        a = 5 - abs(t)
        price = 55 if a == 4 else 85
        assert mc.test(mc.add(mc.negative(-1, a, t), mc.mul(price * 10**9)))
    L = invert(15, lin([-3, -2, -1, 0, 1]), 3)
    assert min(L) > 0 and sum(L) == 408 * L[0]
    print("All projection exceptions and the count 408 passed")


def variance():
    T = invert(16, scale(R(1, 4), lin([1, -1, 2, -2])), 4)
    B = invert(16, scale(R(3, 172), lin([-40, -3, -2, -1, 0, 1, 2])), 4)
    assert T == [R(5, 12), 0, R(-3, 4), 0, R(136, 3)]
    assert min(B) > 0 and 4320 * T[0] - 2 * sum(T) == 1710
    assert 4320 * sum(T[i] ** 2 / B[i] for i in [2, 4]) < 115**2 and 115**2 < 82**2 * 2

    data = json.loads((peer / "count.json").read_text())
    # Constant term and even harmonic coefficients by interpolation.
    Z = [zonal(16, 2 * j, 32, True) for j in range(5)]

    def basis(t):
        return [at(b, t) for b in Z]

    z = solve([basis(j) + [R(20160 if j == 4 else 0)] for j in range(5)])
    assert z[0] > R("124.8")
    A = [10000 * x * x / y for x, y in zip(z[1:], data[2:9:2])]
    F = [[at(zonal(16, j, 4), i) for i in [0, 1, 2]] for j in [0, 2, 4, 6, 8]]
    for N in [4314, 4316, 4318]:
        for omit in [1, 2, 3]:
            sol = solve(
                [r + [R(N - 2 if k == 0 else -2)] for k, r in enumerate(F[:4]) if k != omit]
            )
            v = [2 + sum(a * b for a, b in zip(row, sol)) for row in F[1:]]
            assert v[omit - 1] > 0 and sum(a * b for a, b in zip(v, A)) < 710 * N
    C = R("124.8") - R(40320 * 1710, 685000)
    assert C > 0 and C**2 > 710 * (R(1210, 685) - 1)
    assert R(40320, 326) < R("124.8")
    print("Third-shell estimate at all nine angular moment vertices passed")


def full():
    # Recover the two moment identities by polarization in t+hv.
    for a in [4, 8]:
        for p in range(9):
            if (p - a // 4) % 2 or p * p > 8 * a:
                continue

            def mixed(i, j):
                k = (i + j) // 2
                assert i + j == 2 * k
                m = 0
                for powers in product(range(3), repeat=k):
                    if sum(powers) == j:
                        m += prod([a, 2 * p, 8][l] for l in powers)
                return R([2160, 540, 360, 360][k] * m, comb(i + j, j))

            s = 4 * mixed(4, 2) - 16 * mixed(2, 2) - mixed(4, 0) + 4 * mixed(2, 0)
            t = 4 * mixed(3, 3) - 16 * mixed(1, 3) - mixed(3, 1) + 4 * mixed(1, 1)
            if a == 4:
                assert s == 192 * (4 * p * p - 113) < -192
                continue
            assert s == 192 * (98 + 28 * p * p)
            assert t == 48 * (177 * p + 12 * p**3)
            for d in [6, 14, 22]:
                for v in combinations_with_replacement(range(min(p, 4) + 1), d):
                    if 4 * sum(r**2 for r in v) == 98 + 28 * p * p + d:
                        assert sum(r * (4 * r * r - 1) for r in v) != 177 * p + 12 * p**3
    assert [d for d in range(30) if (1920 - 64 * d) % 512 == 0] == [6, 14, 22]
    print("Polarized moments and integer multiplicities passed")


def total():
    lam = 1 + R(1, 10**13)
    e = R(".00027")
    k = (480 * e - 1) / 72
    assert k < 0 and 0 < 1 + 64 * k + 406 * e < (R("13.2") + 252 * k) / 30
    assert 4320 * (132000 * e - 4320 * k) < 10**11
    budget = 2 * (R(".013") * 132000 + R(".00042") * 1210000 + 2160 * R("2.57"))
    assert lam * (budget + 8 * R(".55") * R("6.6") * 41) < 4 * 4320
    assert R(".00031") * lam * 326 * 82 * 848 < 2 * 4314
    price = R(".00031") * lam * (R(".34") * 408 * 55000 + R(".22") * 4320 * 2300)
    assert price < R(".80") * 4320
    # In units of 1/432000000. Enumerate in increasing paired deficit d.
    unit = 4320 * 100000
    alpha = int((R(368, 9) + R(".71")) * unit)
    cases = 0
    for d in range(2, 4321, 2):
        third = 31 * (685000 if d < 8 else 1210000) * min(100 * d + 248, 4320 - d)
        for t in range(d // 2, d + 1):
            u = d - t
            eta = t - u
            local = 13200 if t == 1 else 33650 - 900 * t + 6 * t * t + 2650 * u
            cost = third + (local + 10 * t + 9830 * eta + 4800 * u) * (unit // 1000)
            assert 675 * (alpha * t - cost) >= 1058 * t * unit
            cases += 1
    print(cases, "positive cases passed at margin 1058/675")


if __name__ == "__main__":
    shared()
    variance()
    full()
    total()
