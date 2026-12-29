"""Directed checks for weighted density by a matrix of two radial kernels.
Run with Python and python-flint. The optional argument --strict changes
precision, quadrature order, subdivisions and Taylor degrees.
"""

import argparse, json, math, sys
from pathlib import Path
from flint import ctx, acb, arb, arb_poly

HERE = Path(__file__).resolve().parent
CROSS = HERE.parent / "cross"
sys.path.insert(0, str(CROSS))
from audit import require, ratio, exp_series, lower, floor_terms, weights, read, physical_strip

DEN = [4, 6, 22, 20, 27, 36, 53, 63]
TNUM = [780, 850, 950, 1065, 1180, 1290, 1410, 1550, 1720, 1920, 2200, 2560, 2980, 3540, 4270, 5100]
UNUM = [580, 650, 740, 850, 985, 1140, 1330, 1570, 1880, 2250]


def T():
    return [ratio(i, 1000) for i in TNUM]


def U():
    return [ratio(i, 1000) for i in UNUM]


def dterms(index):
    """Terms of (s+1/4)D. Also return the leading index and the remainder needed on the tail."""
    if index < 3:
        L = list(floor_terms(ratio(index, 2), 80))
        # All but the two cusp terms are positive on the tail.
        return L, 2, L[0:2]
    data = json.loads((CROSS / "data.json").read_text())
    R, w, N, p = read(data[index - 3])
    require((R * 1000).contains([5125, 5300, 5600, 6000, 6125][index - 3]))
    c1, c2, c3, B, *v = p
    pi = arb.pi()
    y = arb_poly([0, 1])
    q = y * y * (y - 1) ** 2
    m = y + ratio(1, 4)
    A = ((1 + c1 * y) * (y - 1) ** 2 + (c2 + c3 * (y - 1)) * y * y) * m - 4 * pi * B * q
    L = [(4 * pi**2 * r * q * m, pi * t) for r, t in zip(v, weights())] + [(A, pi * ratio(8, 5))]
    return L, 0, L[1:]


def eterms(x):
    """Terms of (s+1/5)E."""
    pi = arb.pi()
    y = arb_poly([0, 1])
    q = pi * y * (y - 1)
    m = y + ratio(1, 5)
    A = (x[0] + x[1] * y) * m - x[-1] * q
    return [(v * q * m, pi * t) for v, t in zip(x[2:-1], T())] + [(A, pi * ratio(32, 25))]


def jterms(b):
    # J, followed by -j.
    pi = arb.pi()
    L = []
    M = []
    for a, h, t in zip(b[:10], b[10:], U()):
        L.append((arb_poly([a, h]), pi * t))
        M.append((arb_poly([-a - 8 * h / (pi * t), h / t**2]) * t ** (-8), pi / t))
    return L, M


def norm(p):
    return sum(abs(c) for c in p.coeffs())


def exp_poly(terms, start, end, steps, degree):
    """Taylor polynomials and uniform errors in a coordinate running from 0 to 1."""
    H = ratio(end - start, steps)
    T = []
    for p, t in terms:
        r = t * H
        require(r > 0)
        T.append(
            (p, t, arb_poly(exp_series(-r, degree)), r ** (degree + 1) / math.factorial(degree + 1))
        )
    for i in range(steps):
        a = start + i * H
        arg = arb_poly([a, H])
        S = arb_poly([])
        err = arb(0)
        for p, t, e, r in T:
            q = p(arg) * (-a * t).exp()
            S += q * e
            err += norm(q) * r
        yield arg, S, err


def determinant(terms, stop, steps, d):
    total = 0
    for (s, D, dD), (_, E, dE), (_, J, dJ) in zip(*(exp_poly(L, 0, stop, steps, d) for L in terms)):
        p = (s + ratio(1, 5)) ** 2
        q = s + ratio(1, 4)
        G = p * D * J - q * E * E
        err = norm(p) * (norm(D) * dJ + dD * norm(J) + dD * dJ) + norm(q) * dE * (2 * norm(E) + dE)
        try:
            total += lower(G, err)
        except ArithmeticError as e:
            raise ArithmeticError("determinant", s[0], e)
    return total


def line_tail(lead, rest, S):
    """Lower bound on leading linear term minus all other absolute values,
    after removing leading exponential, throughout [S,infinity)."""
    p, t = lead
    require(len(p) <= 2 and p[1] > 0)
    b = p(S)
    for q, r in rest:
        require(len(q) <= 2 and (r - t) * S > 1)
        b -= (abs(q[0]) + S * abs(q[1])) * ((t - r) * S).exp()
    require(b > 0, "linear tail", b)
    return b


def spectral(index, x, b, strict):
    D, lead, rest = dterms(index)
    E = eterms(x)
    J, I = jterms(b)
    K = 80 if strict else 64
    S = arb(K)
    pi = arb.pi()
    # (s+1/4)*D >= d*s^5*exp(-r*s).
    P, r = D[lead]
    require(P[5] > 0)
    factor = arb_poly([0, 1])
    expected = P[5] * (factor + ratio(1, 4)) * factor**2 * (factor - 1) ** 2
    require(len(P) == 6 and all(c.contains(0) for c in (P - expected).coeffs()))
    d = P[5] * (1 - 1 / S) ** 2
    for q, t in rest:
        require(t > r and len(q) <= 6)
        d -= sum(abs(c) * S ** (i - 5) for i, c in enumerate(q.coeffs())) * ((r - t) * S).exp()
    require(d > 0, "D tail", d)
    # |(s+1/5)E| <= e*s^3*exp(-u*s).
    u = E[0][1]
    require(all(t > u for p, t in E[1:]))
    e = sum(
        sum(abs(c) * S ** (i - 3) for i, c in enumerate(p.coeffs())) * ((u - t) * S).exp()
        for p, t in E
    )
    require(all(len(p) <= 4 for p, t in E))
    j = line_tail(J[0], J[1:], S)
    delta = 2 * u - r - J[0][1]
    require(
        delta > 0 and d * j > e**2 * (1 + ratio(1, 4) / S) * (-delta * S).exp(), "det tail", d, j, e
    )
    require(sum(b[:10]) > 0)
    leaves = determinant([D, E, J], K, 360 if strict else 256, 36 if strict else 30)
    # Verify -j on the full physical half line starting at 4.
    line_tail(I[-1], I[:-1], S)
    cells = sum(
        lower(P, err)
        for s, P, err in exp_poly(I, 4, K, 300 if strict else 240, 38 if strict else 34)
    )
    score = 2 * x[0] + 16 * sum(p[0] for p, t in I)
    require(score > ratio(1, DEN[index]), "credit", score)
    print(
        "determinant",
        leaves,
        "last diagonal",
        cells,
        "plus tails, credit",
        score.str(10),
        flush=True,
    )


def mixed_tail(x, S):
    pi = arb.pi()
    a = ratio(32, 25)
    b = x[-1]
    require(b > 0)
    lam = a / (a * a + 1)
    require(lam > ratio(1, 11))
    upper = (abs(x[0]) + abs(x[0] + x[1]) + pi * b) * (-pi * S * lam).exp() / a**8
    for v, t in zip(x[2:-1], T()):
        lam = t / (t * t + 1)
        require(lam > ratio(1, 11))
        upper += abs(v) * (-pi * S * lam).exp() / (t * t + 1) ** 4
    lower_bound = pi * b * (pi / 5).sin() * (-pi * ((12 - a) / 5 + S / 11)).exp() / 12**8
    require(upper < lower_bound, "mixed tail", upper, lower_bound)


def mixed(x, strict):
    S = 120 if strict else 106
    mixed_tail(x, arb(S))
    m = 120 if strict else 106
    a = ratio(32, 25)
    pi = arb.pi()
    I = acb(0, 1)
    b = x[-1]
    require(abs(x[0]) < 1 and abs(x[1]) < 100 and 0 < b and b < 1)
    err = 4 * (1 + 15 * a) * 10**9 * ratio(1, 2) ** (2 * m)
    terms = []
    for i in range(m):
        u, w = arb.legendre_p_root(m, i, True)
        y = (1 + u) / 2
        z = a - I * y
        h = x[0] + (x[0] + x[1]) * (-pi * I * y).exp() + pi * b * (-pi * I * (1 - y) / 5).exp()
        terms.append((w * h * z ** (-8) / 2, pi / z))
        for t in (a, 2 * a, 4 * a, 8 * a):
            z = t * (1 + y)
            v = -pi * b * (pi / 5).sin() * (-pi * (z - a) / 5).exp()
            terms.append((t * w * v * z ** (-8) / 2, pi / z))
    for v, t in zip(x[2:-1], T()):
        z = t - I
        terms.append((I * v * z ** (-8), pi / z))
    A = [(acb(c), acb(l)) for c, l in terms]
    leaves = physical_strip(A, err, arb(4), arb(S), 440 if strict else 340, 36 if strict else 32)
    print("mixed", leaves, "plus tail", flush=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--strict", action="store_true")
    parser.add_argument("--row", type=int, choices=range(8))
    args = parser.parse_args()
    ctx.prec = 270 if args.strict else 210
    data = json.loads((HERE / "data.json").read_text())
    require(len(data) == len(DEN))
    print("Precision", ctx.prec, flush=True)
    for i, row in enumerate(data):
        if args.row is not None and args.row != i:
            continue
        print("Row", i, "requires 1/" + str(DEN[i]), flush=True)
        require(len(row["x"]) == len(TNUM) + 3 and len(row["b"]) == 2 * len(UNUM))
        require(all(type(k) is int for k in row["x"] + row["b"]))
        x, b = [[ratio(k, 10**14) for k in row[name]] for name in ("x", "b")]
        spectral(i, x, b, args.strict)
        mixed(x, args.strict)
    print("All requested rows passed.")


if __name__ == "__main__":
    main()
