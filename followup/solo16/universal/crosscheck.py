"""Independent check of the universal inequality with one projection.
Exact construction of tensor Taylor tables for the box checker.
"""

from pathlib import Path
import argparse
from concurrent.futures import ThreadPoolExecutor
import struct, sys, json, subprocess, hashlib
from math import comb, factorial as fac
from tempfile import TemporaryDirectory
from fractions import Fraction
from itertools import product
from flint import fmpq as Q, fmpq_poly as P, fmpq_mat as M

here = Path(__file__).resolve().parent
top = here.parent
sys.path[:0] = [str(top), str(top.parents[1] / "sprint/a28/bv3")]
from partner_cross import x, gram, basis, quad, univar, long_value
from even_check import need, polynomials, positive_ray
from independent import build, triples, entry, gegen

if not __debug__:
    raise ValueError("enable assertions")
U = 1 << 48


def read(doc):
    N = (1 << 16) - 1
    z, G, s = doc["z"], doc["G"], doc["unit"]
    T = Q(doc["T"])
    eps = Q(doc["e"])
    need(type(s) == int and s > 0 and Q(doc["sigma"]) == 16 and doc["h"] == 1)
    need(1 < T < Q(7, 4) and 0 < eps < Q(1, 10) and all(type(v) == int for v in z))
    p, k = len(G) // 2, len(G[-1])
    need(k >= 2 and len(G) == 2 * p + 1)
    for i, g in enumerate(G):
        need(
            len(g) == k + int(i == 0)
            and all(len(r) == len(g) and all(type(v) == int for v in r) for r in g)
        )
        gram(g)
    f, g = polynomials(z)
    n = fac(len(z) + 6) // fac(7)
    need(g[0] > 0)
    charge = 0
    if "short_counts" in doc:
        fees = doc["short_counts"]
        need(all(type(v) is int and v >= 0 for v in fees))
        a0, a1, a2, a3, a4 = fees
        charge = 7031*a0 + 7161*a1 + 7670*a2 + 7220*a3 + 7244*a4
        print("Five prices", fees, "total", Q(charge,s), flush=True)
    if "taper_counts" in doc:
        ramps = doc["taper_counts"]
        a, b0, c0 = ramps
        need(all(type(v) is int and v >= 0 for v in ramps))
        linear_paid = 7040 * a + 7045 * b0 + 7070 * c0
        charge += linear_paid
        print("Three linear scores", ramps, "total", Q(linear_paid, s), flush=True)
    ratio = Q(256, fac(8)) * (f[0] + Q((G[0][0][0] + 2 * charge) * n, 2 * N)) / g[0]
    need(0 < ratio < Q(str(Fraction(doc["claim"]))))
    print("Matrix checks", len(G), "upper ratio", ratio, flush=True)
    H = P(f)(x * 16) * Q(N, n * s)
    print(
        "Rays",
        positive_ray(g),
        positive_ray([-int(v) for v in H(T + x).numer().coeffs()]),
        flush=True,
    )
    (a,) = doc["caps"]
    w = a["cap"]
    need(w["dim"] == 16)
    c, _, _, tri, diag, _ = build(w)
    stats, depth = triples(tri, w["d_bv"], c)
    print("Spherical projection", stats, "depth", depth, flush=True)
    F, m = Q(a["f"]), a["m"]
    need(type(m) == int and m >= 2 and F > 1)
    end = 1 + (T - 1) / F
    need(1 - Q(1, 2) / end <= c)
    b = entry(w["b"]["b11"])
    need(b >= 0)
    B = [list(map(entry, r)) + [0] for r in w["G"][0]["entries"]]
    B = M(B + [[0] * len(B) + [b]])
    W = M(a["W"]) / s
    rho = Q(a["rho"], s)
    C = M(a["C"]) / s
    need(rho > 0)
    gram((C - (W * B * W.transpose()) / rho).tolist())
    l = C.nrows()
    Y = [gegen(16, i, x) for i in range(w["d_bv"] + 1)] + [P([1])]
    V = [sum(a * b for a, b in zip(row, Y, strict=True)) for row in (W * B).tolist()]
    # Short diagonal in the squared-radius variable.
    cut = (T - x) / (T - 1)
    L = ((end - x) / (end - 1)) ** m
    A = basis(x, k, T - 1)
    S = [p * cut for p in A]
    D = (quad(G[0], [1] + S, [1] + S) - G[0][0][0]) / 2
    for j, g in enumerate(G[1:], 1):
        D += quad(g, S, S) * (x if j % 2 else 1) / 2
    D = D / s
    extra = basis(x, l, T - 1)
    D2 = cut * L * quad(C.tolist(), extra, extra)
    E = P([Q(8**j, fac(j)) for j in range(128)])
    err = Q(16**128, fac(128)) / (1 - Q(16, 129))
    segs = [(1, end, D + D2), (end, T, D)]
    if "diamond" in doc:
        g = doc["diamond"]
        need(type(g) == int and 0 < g <= 10**9 and 5 * T >= 8 and end > Q(2009, 2000))
        v = Q(g, 10**15) * 540**2 * cut * (1 - ((x - 1) * Q(2000, 9)) ** 6)
        segs[0:1] = [(1, Q(2009, 2000), D + D2 + v), (Q(2009, 2000), end, D + D2)]
    if "short_counts" in doc:
        # Split in r = |x|^2/4. Use the score immediately after the left endpoint.
        stops = [Q(2001,2000), Q(401,400), Q(101,100)]
        ends = [Q(2**28,j*j) for j in (16370, 16357, 16345, 16335)]
        need(1 < min(stops + ends) and max(stops + ends) < T)
        out = []
        for lo, hi, ds in segs:
            edges = [lo] + sorted({j for j in stops+ends if lo < j < hi}) + [hi]
            for left,right in zip(edges,edges[1:]):
                bin_index = sum(e <= left for e in ends)
                weight = (Q(1), Q(197,200), Q(971,1000), Q(479,500), Q(0))[bin_index]
                val = sum(v for v,e in zip(fees[:3],stops) if left < e)
                credit = (val + weight*(a4 + (a3 if bin_index < 3 else 0))) / s
                out.append((left,right,ds-credit))
        segs = out
    if "taper_counts" in doc:
        stops = [Q(33, 32), Q(83, 80), Q(21, 20)]
        need(T > stops[-1])
        out = []
        for lo, hi, ds in segs:
            edges = [lo] + [e for e in stops if lo < e < hi] + [hi]
            for left, right in zip(edges, edges[1:]):
                debit = sum(Q(v, s) * (e - x) / (e - 1) for v, e in zip(ramps, stops) if left < e)
                out.append((left, right, ds - debit))
        segs = out
    for lo, hi, ds in segs:
        r = lo + (hi - lo) * x
        v = ds(r)
        print(
            "Diagonal",
            lo,
            hi,
            univar(-v * E(r) - H(r) - err * sum(abs(a) for a in v.coeffs())),
            flush=True,
        )
    # Represent K as a sum of row(R) matrix row(S)' times angle(t).
    terms = []
    for j, g in enumerate(G):
        d = [p(x * x) * x ** (j % 2) for p in A]
        Z = M([row[-k:] for row in g[-k:]]) / s
        terms.append((d, Z, gegen(16, j, x) / comb(13 + j, j)))
    cap = []
    v = [L(x * x), (cut * L**2)(x * x)]
    sw = M([[0, 1], [1, 0]])
    cap.append((v, sw, rho * (diag + b)))
    for u, h in zip(extra, V, strict=True):
        cap.append(([v[0], (u * L)(x * x)], sw, 2 * h))
    return H, T, end, eps, terms, cap


def emit(out, docs):
    H, T, end, eps, terms, cap = docs

    def put(*vals):
        out.write(struct.pack("<%dq" % len(vals), *vals))

    def fixed(q):
        return int((U * q).floor())

    put(*map(fixed, (T, end, eps)))
    for j in range(24, 73):
        # Polynomial upper bound in U-scaled units on |16d-j|<=1.
        q = long_value(U * H, Q(j - 1, 16), Q(j + 1, 16))((1 + x) / 2)
        need(all(c.q == 1 for c in q.coeffs()))
        put(len(q.coeffs()), *map(int, q.coeffs()))
    for flag, rows in enumerate([terms, terms + cap]):
        n = 1 + max(v.degree() for vs, _, _ in rows for v in vs)
        m = 1 + max(p.degree() for _, _, p in rows)
        # Side variables 32(R-1)-i, 32(S-1)-j. Angle variable 32t-k.
        # Each table is the full polynomial in these three shifted variables.
        h = 10 if not flag else 6
        # At T <= 1.64 the shifted radius 32*(sqrt(T)-1) is below 9.
        # Avoid an unused row at 10 with very large high-degree coefficients.
        if n >= 20 and not flag and T <= Q(41, 25):
            h = 9
        put(n, m, h)
        angle = M(
            [[p((k + x) / 32)[b] for k in range(-32, 23) for b in range(m)] for _, _, p in rows]
        )
        J, denj = angle.numer_denom()
        AA = []
        for vs, Z, _ in rows:
            a = []
            for i in range(h + 1):
                rr = 1 + (i + x) / 32
                vec = [v(rr) for v in vs]
                a.append(M([[v[b] for v in vec] for b in range(n)]))
            AA.append([[(u * Z) * v.transpose() for v in a] for u in a])
        for i in range(h + 1):
            large = 0
            for j in range(i, h + 1):
                A = M([r[i][j].entries() for r in AA]).transpose()
                K, denk = A.numer_denom()
                # Pack floor(U*coefficient), upper bound larger by 1 unit.
                den = int(denk * denj)
                need(den > 0)
                data = [(int(w) << 48) // den for w in (K * J).entries()]
                large = max(large, max(map(abs, data)))
                put(*data)
            print("Table", flag, "row", i, "size", n, m, "largest", large / U, flush=True)


def run(name, jobs=1):
    need(1 <= jobs <= 64)
    data = Path(name).read_bytes()
    print("Input", hashlib.sha256(data).hexdigest(), flush=True)
    obj = json.loads(data)
    flags = []
    if obj.get("shares") in ("adaptive", "trace", "wide", "flat"):
        a = obj["neck"]
        need(type(a) == int and 0 < a <= (25000 if obj["shares"] in ("wide", "flat") else 9000))
        need(a <= 1000000 * Q(obj["e"]) <= 40000 and 5 * Q(obj["T"]) >= 8)
        flags.append(f"-DADAPTIVE={a}")
        if obj["shares"] in ("trace", "wide", "flat"):
            mode = {"trace": 1, "wide": 2, "flat": 3}[obj["shares"]]
            flags.append(f"-DTRACE_SHARES={mode}")
            print("Cubic trace bound", mode, flush=True)
        print("Varying linear taper", a, flush=True)
    elif "shares" in obj:
        need(obj["shares"] in ("integer", "weighted", "obtuse", "rank") and 100 * Q(obj["e"]) <= 1)
        flags.append("-DINTEGER_SHARES")
        if obj["shares"] in ("weighted", "obtuse", "rank"):
            need(5 * Q(obj["T"]) >= 8)
            if obj["shares"] in ("obtuse", "rank"):
                flags.append("-DOBTUSE_SHARES")
                print("Obtuse projection and integer taper", flush=True)
            if obj["shares"] == "rank":
                flags.append("-DRANK_SHARES")
                print("Affine dependencies and weighted lens counts", flush=True)
            flags.append("-DWEIGHTED_SHARES")
            print("Weighted Cauchy bound", flush=True)
        print("Checking refined integer shares", flush=True)
    with TemporaryDirectory() as tmp:
        coeff = Path(tmp) / "data.bin"
        exe = Path(tmp) / "boxes"
        with coeff.open("wb") as file:
            emit(file, read(obj))
        if "diamond" in obj:
            source = top.parent / "general16/diamond"
            subprocess.run([sys.executable, "-B", source / "check.py"], check=True)
            values = json.loads((source / "table.json").read_text())
            need(len(values) == 1511 and all(type(x) == int and 0 <= x < 10**7 for x in values))
            (Path(tmp) / "diamond_knots.h").write_text(
                "constexpr int knots[]=" + str(values).replace("[", "{").replace("]", "}") + ";\n"
            )
            flags.extend(["-I", str(tmp), f"-DDIAMOND={obj['diamond']}"])
            print("Verified overlap table and price", obj["diamond"], flush=True)
        subprocess.run(
            ["c++", "-std=c++20", "-O3", *flags, here / "integer.cc", "-o", exe], check=True
        )
        def part(n):
            cmd = [exe, coeff, str(test), str(n), str(jobs)]
            with subprocess.Popen(cmd, text=True, stdout=subprocess.PIPE) as runner:
                last = None
                for line in runner.stdout:
                    print(line, end="", flush=True)
                    last = line
                need(runner.wait() == 0 and last is not None)
                if jobs == 1:
                    need(last == "Integer case %d PASS\n" % test)
                    return 0
                total = int(last.split()[-2])
                need(last == f"Integer case {test} part {n} of {jobs} PASS across {total} roots\n")
                return total

        for test in (0, 1):
            with ThreadPoolExecutor(max_workers=jobs) as pool:
                totals = list(pool.map(part, range(jobs)))
            need(len(totals) == jobs and len(set(totals)) == 1)
            if jobs > 1:
                print(f"Integer case {test} PASS", flush=True)
    print("CROSS PASS 16D density <", obj["claim"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("input", type=Path, nargs="?", default=here / "weighted9" / "claim.json")
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    run(args.input, args.jobs)
