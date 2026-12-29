"""Directed enclosure of the five Fourier tests for pieces.
Only Python and python-flint required. Run from any directory.
"""

from pathlib import Path
import math
import argparse
import json
from flint import ctx, acb_mat, arb_poly, arb, acb


def require(test, *context):
    if not test:
        raise ArithmeticError(*context)


def ratio(p, d=1):
    return arb(p) / d


def exp(x):
    return x.exp()


def weights():
    return [ratio(t, 100) for t in (90, 100, 115, 132, 170, 200, 250, 380)]


def read(row):
    x = [ratio(t, 10**13) for t in row["p"]]
    require(len(x) == 12 and x[3] > 0 and x[4] > 0)
    return ratio(row["R"], 1000), ratio(row["k"], 2), row["N"], x


def lower(p, error, depth=0):
    # Every partial sum above error suffices on [0,1] by Abel summation.
    a = arb(0)
    for c in p.coeffs():
        a += c
        if not a > error:
            require(depth < 15, "failed at left", p[0], error)
            return sum(
                lower(p(arb_poly([ratio(j, 2), ratio(1, 2)])), error, depth + 1) for j in (0, 1)
            )
    require(a > error, "zero polynomial")
    return 1


def exp_series(t, d):
    l = [t * 0 + 1]
    for j in range(1, d + 1):
        l.append(l[-1] * t / j)
    return l


def spectral_strip(terms, bound, steps, d, atzero):
    # Terms P(s) exp(-t*s), t>0. Taylor on [a,a+H].
    H = ratio(bound, steps)
    T = []
    for p, t in terms:
        r = t * H
        require(r > 0)
        T.append((p, t, arb_poly(exp_series(-r, d)), r ** (d + 1) / math.factorial(d + 1)))
    leaves = 0
    for i in range(steps):
        a = i * H
        arg = arb_poly([a, H])
        S = arb_poly([])
        err = arb(0)
        for p, t, ex, b in T:
            q = p(arg) * exp(-a * t)
            S += q * ex
            err += sum(abs(c) for c in q.coeffs()) * b
        if atzero and i == 0:
            # S(0) cancels symbolically. The remainder is O(y^(d+1)).
            require(S[0].contains(0))
            S = arb_poly(S.coeffs()[1:])
        try:
            leaves += lower(S, err)
        except ArithmeticError as e:
            raise ArithmeticError("spectral", a, atzero, e)
    return leaves


def spectral_tail(terms, base, beta, threshold):
    # base polynomial dominates beta*s^5 after removal of its exponential.
    S = arb(threshold)
    b = arb(0)
    for p, t in terms:
        require(t > base)
        require(len(p) <= 6)
        b += sum(abs(c) * S ** (i - 5) for i, c in enumerate(p.coeffs())) * exp(-(t - base) * S)
    require(beta > b, "spectral tail", beta, b)


def floor_terms(w, M):
    L = arb(16).log()
    pi = arb.pi()
    y = arb_poly([0, 1])
    q = y * y * (y - 1) ** 2 * (y + ratio(1, 4))
    alpha = 1 - 2 * w / 3
    for k, A, B in [
        (0, 2, -2 * L - 2 * w + 7 * alpha / 16),
        (1, alpha / 16, -((1 - w) * (L + 2) + w * (L + 3) / 3) / 16),
    ]:
        yield (
            0.5
            * exp(2 * pi * k)
            * (A + (2 * pi * A + B) * (y - k))
            * (y - (1 - k)) ** 2
            * (y + ratio(1, 4)),
            2 * pi,
        )
    for i in range(M // 2, 2 * M):
        t = ratio(i, M)
        r = exp(-pi * t)
        u = ((1 - 2 * r) / (1 + 2 * r / (1 - r**3))) ** 4
        require(u > 0 and u < 1)
        tau = -(1 - u).log()
        g = ((2 / u - 1) * tau - 2) / (16 * r)
        h = ((6 / u**2 - 6 / u + 1) * tau - 6 / u + 3) / (48 * r)
        v = pi * ((1 - w) * g + w * h) / (2 * M)
        require(v > 0)
        yield (v * q, pi * (t + ratio(1, 2 * M)))


def spectrum(w, x, strict):
    c1, c2, c3, B, *p = x
    a = ratio(8, 5)
    pi = arb.pi()
    y = arb_poly([0, 1])
    m = y + ratio(1, 4)
    q = y * y * (y - 1) ** 2
    P = ((1 + c1 * y) * (y - 1) ** 2 + (c2 + c3 * (y - 1)) * y * y) * m - 4 * pi * B * q
    freq = [(4 * pi**2 * v * q * m, pi * t) for v, t in zip(p, weights())] + [(P, pi * a)]
    upper = list(floor_terms(w, 80))
    cutoff = 32
    # F >= 0 for s >= 32 using atom t=0.9.
    spectral_tail(freq[1:], freq[0][1], freq[0][0][5] * ratio(31, 32) ** 2, cutoff)
    # upper >= F there by just the first Jensen interval.
    # Both terms from t>=2 are nonnegative on this ray.
    spectral_tail(freq, upper[2][1], upper[2][0][5] * ratio(31, 32) ** 2, cutoff)
    intervals = 160 if strict else 128
    degree = 34 if strict else 30
    lo = spectral_strip(freq, cutoff, intervals, degree, False)
    hi = spectral_strip(upper + [(-p, t) for p, t in freq], cutoff, intervals, degree, True)
    print("Spectrum", lo, hi, "intervals plus two tails", flush=True)


def spatial_tail(x, cutoff):
    a = ratio(8, 5)
    pi = arb.pi()
    c1, c2, c3, B, *p = x
    # Compare upper bounds at n=current cutoff with part of the ray on [10,11].
    # All positive upper bounds decay at least as fast as exp(-pi*n/10).
    lam = a / (a * a + 4)
    require(lam > ratio(1, 10))
    b = (2 + abs(c1) / pi + 2 * abs(c2) + abs(c3) / pi + 4 * B) * exp(-pi * cutoff * lam) / a**8
    for v, t in zip(p, weights()):
        lam = t / (t * t + 4)
        require(lam > ratio(1, 10))
        b += (
            2 * abs(v) * (exp(-pi * cutoff / t) / t**8 + exp(-pi * cutoff * lam) / (t * t + 4) ** 4)
        )
    ray = 2 * B * exp(-pi * ((11 - a) / 4 + ratio(cutoff, 10))) / 11**8
    require(b < ray, "physical tail", b, ray)


def quadrature(x, m):
    pi = arb.pi()
    a = ratio(8, 5)
    I = acb(0, 1)
    c1, c2, c3, B, *p = x
    # Uniform Gauss-Legendre error via Taylor series on complex disks.
    require(abs(c1) < 3 and abs(c2) < 2 and abs(c3) < 2 and B < ratio(1, 5))
    err = 2 * 26 * 10**13 * ratio(2, 5) ** (2 * m) / ratio(3, 5)
    require(err < ratio(1, 10**40))
    terms = []
    for j in range(m):
        u, w = arb.legendre_p_root(m, j, True)
        for k in (0, 1):
            z = a + I * ((u + 1) / 2 + k)
            v = z - 2 * I - a
            phi = (v + c1 / pi + (c2 * v + c3 / pi) * exp(pi * v)) / 4 - B * exp(-pi * v / 4)
            terms.append((I * w * phi * z ** (-8), pi / z))
        for t in (a, 2 * a, 4 * a, 8 * a):
            z = t * (3 + u) / 2
            terms.append((-B * t * w * exp(-pi * (z - a) / 4) / z**8, pi / z))
    for v, t in zip(p, weights()):
        z = t - 2 * I
        terms.extend([(2 * v / t**8, pi / t), (-2 * v / z**8, pi / z)])
    return [(acb(c), acb(l)) for c, l in terms], err


def physical_strip(terms, error, start, stop, steps, d, envelope=None):
    H = (stop - start) / steps
    # Real part of sum of complex exponentials. Expand about each left end.
    # Matrix row for one interval. Column for each term.
    base = acb_mat([[v * exp(-l * (start + H * j)) for v, l in terms] for j in range(steps)])
    # Column k<=d of E gives the k-th term. Last column bounds the remainder
    # after absolute values are taken on the left. Re(l)>0.
    E = []
    for v, l in terms:
        require(l.real > 0)
        E.append(exp_series(-l * H, d) + [abs(l * H) ** (d + 1) / math.factorial(d + 1)])
    Q = base * acb_mat(E)
    leaves = 0
    for j in range(steps):
        a = start + j * H
        P = arb_poly([-Q[j, k].real for k in range(d + 1)])
        err = error + sum(abs(base[j, k]) * E[k][-1] for k in range(len(terms)))
        if envelope is not None:
            v = (stop - a) * envelope * exp(-ratio(3, 2) * (a - 4))
            r = ratio(3, 2) * H
            P += v * arb_poly([arb(1), -H / (stop - a)]) * arb_poly(exp_series(-r, d))
            err += abs(v) * r ** (d + 1) / math.factorial(d + 1)
        try:
            leaves += lower(P, err)
        except ArithmeticError as e:
            raise ArithmeticError("physical", a, e)
    return leaves


def space(R, N, x, strict):
    cutoff = 104
    spatial_tail(x, cutoff)
    terms, error = quadrature(x, 80 if strict else 72)
    z0 = sum(v.real for v, l in terms) + error
    require(0 < z0 and z0 < ratio(1, 16))
    # z0 encloses an upper bound on the actual value at 0.
    env = (ratio(1, 16) - z0) / ((R - 4) * N)
    d = 34 if strict else 30
    lo = physical_strip(terms, error, arb(4), R, 20 if strict else 16, d, env)
    hi = physical_strip(terms, error, R, arb(cutoff), 330 if strict else 250, d)
    print("Physical", lo, hi, "intervals plus tail. Upper estimate at zero", z0.str(10), flush=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--strict", action="store_true")
    args = parser.parse_args()
    ctx.prec = 270 if args.strict else 210
    print("Precision", ctx.prec, flush=True)
    data = json.loads(Path(__file__).with_name("data.json").read_text())
    require(
        [(r["R"], r["k"], r["N"]) for r in data]
        == [(5125, 0, 3000), (5300, 1, 3300), (5600, 2, 3800), (6000, 2, 4220), (6125, 2, 4320)]
    )
    for row in data:
        print("Case", row["R"], row["k"], row["N"], flush=True)
        R, w, N, p = read(row)
        spectrum(w, p, args.strict)
        space(R, N, p, args.strict)
    print("PASS")


if __name__ == "__main__":
    main()
