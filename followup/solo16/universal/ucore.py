"""Exact part of the proof and interval coefficient writer. Requires python-flint."""

from pathlib import Path
import math, sys, struct, json, os, subprocess
from fractions import Fraction
from hashlib import sha256
from tempfile import TemporaryDirectory
import numpy as np
from flint import fmpq as Q, fmpq_poly as P, fmpq_mat as Mat

if not __debug__:
    raise RuntimeError("Assertions must be enabled")
top = Path(__file__).resolve().parents[1]
root = top.parents[1]
sys.path[:0] = [str(root / "sprint/a19/bv3"), str(top)]
from certificate import number, dyad, gegen, polynomial, triple_input
from partner_check import cheb, radial, bilinear

X = P([0, 1])
N = 65535


def need(test, *args):
    if not test:
        raise ValueError(*args)


def psd(m):
    if not isinstance(m, Mat):
        m = Mat(m)
    need(m == m.transpose() and m.nrows() > 0)
    a = m.tolist()
    for i in range(1, len(a) + 1):
        need(Mat([v[:i] for v in a[:i]]).det() > 0, "definiteness", i)


def ray(q, depth=0):
    c = q.numer().coeffs()
    if min(c) >= 0:
        return 1
    need(depth < 80 and c[0] >= 0 and c[-1] >= 0, "ray", depth)
    a = P(P(q.coeffs()[::-1])(2 * X + 1).coeffs()[::-1])
    return ray(a, depth + 1) + ray(q(2 * X + 1), depth + 1)


def line(q, l, r):
    a = q(l + (r - l) * X)
    need(a(0) > 0 and a(1) > 0)
    return ray(P(a.coeffs()[::-1])(X + 1))


def check_source(w):
    src = (
        root
        / "external/alexlegeartis_SpherePackings/research/nested_counts_37_20261225/calistra/bv3_c11_verifier.c"
    )
    need(
        sha256(src.read_bytes()).hexdigest()
        == "2d2675e1eb171aa4d8501f307c9955c95eca46b11024680e3bbc32d7461e13ea"
    )
    with TemporaryDirectory() as tmp:
        exe = Path(tmp) / "sphere"
        path = exe.with_suffix(".json")
        path.write_text(triple_input(w))
        subprocess.run(
            ["cc", "-O3", "-std=c11", "-ffp-contract=off", "-fno-fast-math", src, "-lm", "-o", exe],
            check=True,
        )
        s = subprocess.run([exe, "--cert", path], text=True, capture_output=True, check=True).stdout
        need(
            "C11_INDEPENDENT_CHECK PASS" in s
            and " dim=16 " in s
            and "exact_rational_ldlt_pd=PASS" in s
            and "3d_domain_T_le_0=PASS" in s
        )
        print(*s.splitlines()[1:3], sep="\n", flush=True)


class Correction:
    def __init__(self, l, unit, T):
        w = l["cap"]
        need(w["dim"] == 16)
        check_source(w)
        c = dyad(float.fromhex(w["s0_hex"]))
        self.m = m = l["m"]
        self.f = f = Q(l["f"])
        need(type(m) == int and m >= 2 and f > 0 and 1 - 1 / (2 * (1 + (T - 1) / max(1, f))) <= c)
        b = number(w["b"]["b11"])
        need(b >= 0)
        self.rho = rho = Q(l["rho"], unit)
        need(rho > 0)
        B = Mat(
            [[number(y) for y in row] + [0] for row in w["G"][0]["entries"]]
            + [[0] * (w["d_bv"] + 1) + [b]]
        )
        C = Mat(l["C"]) / unit
        self.C = C.tolist()
        W = Mat(l["W"]) / unit
        psd(rho * C - W * B * W.transpose())
        self.ell = len(self.C)
        self.diag = polynomial(w, True, Q(0))[2] + b
        y = gegen(16, w["d_bv"]) + [P([1])]
        self.cross = [sum(p * v for p, v in zip(row, y, strict=True)) for row in (W * B).tolist()]
        print(
            "Projection",
            c,
            "degrees",
            self.diag.degree(),
            self.cross[0].degree(),
            "rows",
            self.ell,
            flush=True,
        )


class Proof:
    def __init__(self, obj):
        z = obj["z"]
        G = obj["G"]
        unit = obj["unit"]
        self.h = h = obj["h"]
        self.sigma = sigma = Q(obj["sigma"])
        self.T = T = Q(obj["T"])
        self.e = e = Q(obj["e"])
        need(1 < T < 2 and 0 < e < Q(1, 5) and 0 < sigma <= 24 and type(h) == int and h >= 1)
        need(type(unit) == int and unit > 0 and type(z) == list and all(type(t) == int for t in z))
        self.p = p = len(G) // 2
        self.k = k = len(G[0]) - 1
        need(p >= 1 and k >= 2 and len(G) == 2 * p + 1)
        for i, m in enumerate(G):
            need(
                len(m) == k + (i == 0)
                and all(len(r) == len(m) and all(type(t) == int for t in r) for r in m)
            )
            psd(m)
        # Optional short-distance counts, in the same integer units as G.
        # See general16/tier. The five bounds have separate angular proofs.
        paid = 0
        if "short_counts" in obj:
            eta = obj["short_counts"]
            need(len(eta) == 5 and all(type(a) == int and a >= 0 for a in eta))
            prices = (7031, 7161, 7670, 7220, 7244)
            paid = sum(a * b for a, b in zip(eta, prices))
            print("Short-distance cost", Q(paid, unit), flush=True)
        # Linear weights at squared distance 4+x, proved in general16/mean280/taper/total.
        ramps = []
        if "taper_counts" in obj:
            taper = obj["taper_counts"]
            need(len(taper) == 3 and all(type(a) == int and a >= 0 for a in taper))
            amount = sum(a * b for a, b in zip(taper, (7040, 7045, 7070)))
            paid += amount
            print("Linear taper cost", Q(amount, unit), flush=True)
            # Convert the width in x to a width in the variable r = (4+x)/4.
            widths = (Q(1, 32), Q(3, 80), Q(1, 20))
            need(T > 1 + max(widths))
            ramps = [(d, Q(a, unit)) for a, d in zip(taper, widths)]
        f, q = radial(z)
        ratio = (sigma / 8) ** 8 * (f(0) + Q(G[0][0][0] + 2 * paid, 2 * N)) / (math.factorial(8) * q(0))
        need(q(0) > 0 and 0 < ratio < Q(str(Fraction(obj["claim"]))))
        print("Gram tests", len(G), "upper ratio", ratio, "<", obj["claim"], flush=True)
        self.F = F = f(sigma * X / 16) * Q(N, unit)
        print("Rays", ray(q(11 * X)), ray(-F(T + 11 * X)), flush=True)
        self.caps = caps = [Correction(l, unit, T) for l in obj["caps"]]
        r = 1 + (T - 1) * X
        V = cheb(2 * X - 1, k)
        w = (1 - X) ** h
        D = sum(Q(v, unit) * a for v, a in zip(G[0][0][1:], V, strict=True)) * w
        rows = []
        for i, m in enumerate(G):
            m = [[Q(a, unit) for a in b[-k:]] for b in m[-k:]]
            D += bilinear(m, V, V) * w * w * (r if i % 2 else 1) / 2
            rows.append(m)
        self.G = rows
        cuts = sorted(set([Q(0), Q(1)] + [1 / a.f for a in caps if a.f > 1]))
        if "diamond" in obj:
            g = obj["diamond"]
            need(type(g) == int and 0 < g <= 10**9 and h == 1 and T >= Q(8, 5))
            split = Q(9, 2000) / (T - 1)
            extra = Q(g * 540**2, 10**15) * w * (1 - (X / split) ** 6)
            cuts = sorted(set(cuts + [split]))
        refunds = []
        if "short_counts" in obj:
            # Represent each nonincreasing score as a sum of indicator functions.
            refunds.extend((Q(j, 4000), Q(v, unit)) for j, v in zip((2, 10, 40), eta[:3]))
            for count, v in zip((3, 4), eta[3:]):
                levels = [1000, 985, 971, 958][:count] + [0]
                for i, a in enumerate((16370, 16357, 16345, 16335)[:count]):
                    jump = Q(v * (levels[i] - levels[i+1]), 1000 * unit)
                    refunds.append((Q(16384, a)**2 - 1, jump))
            need(all(0 < d < T - 1 for d, _ in refunds))
            cuts = sorted(set(cuts + [d / (T - 1) for d, _ in refunds]))
        if ramps:
            cuts = sorted(set(cuts + [d / (T - 1) for d, _ in ramps]))
        E = P([Q((-1) ** i, math.factorial(i)) for i in range(183)])
        ex = [q(sigma * r / 2) for q in (E, E - E[182] * X**182)]
        for l, u in zip(cuts, cuts[1:]):
            J = D - sum(v for d, v in refunds if u * (T - 1) <= d)
            for d, a in ramps:
                if u * (T - 1) <= d:
                    J -= a * (1 - (r - 1) / d)
            if "diamond" in obj and u <= split:
                J += extra
            for a in caps:
                if u * a.f <= 1:
                    v = cheb(2 * X - 1, a.ell)
                    J += w * (1 - a.f * X) ** a.m * bilinear(a.C, v, v)
            print("Radial interval", l, u, *[line(-J - F(r) * w, l, u) for w in ex], flush=True)


def enclosure(v):
    u = Q(v)
    y = int(u.p) / int(u.q)
    lo, hi = y, y
    t = dyad(y)
    if t < u:
        hi = math.nextafter(y, math.inf)
    if t > u:
        lo = math.nextafter(y, -math.inf)
    need(dyad(lo) <= u <= dyad(hi))
    return lo, hi


class Tables:
    def __init__(self, fh):
        self.f = fh

    def ints(self, *v):
        self.f.write(struct.pack("<" + "i" * len(v), *v))

    def nums(self, *v):
        self.f.write(struct.pack("<" + "dd" * len(v), *(y for x in v for y in enclosure(x))))

    def pieces(self, seq, d, low, hi, res):
        self.ints(len(seq), d, low, hi, res)
        for j in range(low, hi + 1):
            t = X + Q(j, res)
            for p in seq:
                row = p(t)
                need(row.degree() <= d)
                self.nums(*(row[a] for a in range(d + 1)))

    def emit(self, a):
        self.ints(a.k, a.p, a.h, len(a.caps))
        self.nums(a.T, a.e, a.sigma)
        pol = gegen(16, 2 * a.p)
        pol = [p / p(1) for p in pol]
        for odd in (0, 1):
            v = [P(p.coeffs()[odd::2]) for p in pol[odd::2]]
            M = a.G[odd::2]
            A = [
                sum(t * w[i][j] for t, w in zip(v, M, strict=True))
                for i in range(a.k)
                for j in range(a.k)
            ]
            self.pieces(A, a.p - odd, 0, 24, 24)
        for c in a.caps:
            self.ints(c.m, c.ell)
            self.nums(c.f, c.rho)
            self.pieces([c.diag], c.diag.degree(), -32, 32, 32)
            self.pieces(c.cross, max(p.degree() for p in c.cross), -32, 32, 32)
        self.pieces([a.F], a.F.degree(), 16, 74, 16)


def stage(doc, tmp):
    a = Proof(doc)
    with open(tmp, "wb") as f:
        Tables(f).emit(a)
    print("Interval tables", Path(tmp).stat().st_size, "bytes", flush=True)


if __name__ == "__main__":
    stage(json.load(open(sys.argv[1])), sys.argv[2])
