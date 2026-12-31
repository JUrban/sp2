"""Taylor check using rational polynomial arithmetic in python-flint."""

from flint import fmpq as Q, fmpq_poly as Poly
import hashlib, json, lzma
from pathlib import Path

here = Path(__file__).resolve().parent
total = here.parents[1] / "mean280/taper/total"
files = [
    ("eighth", 7040, Q(1, 8), "ab841b3f6a23c510580b8d8d817fff446da6ad4bd8a0981c21a6abb38221069e"),
    (
        "twentieths",
        7045,
        Q(3, 20),
        "fb973af5055f20b2053e6e0c49e7a7a6b6d04d43ff496636d5808197777fe9cc",
    ),
    ("fifth", 7070, Q(1, 5), "8d4d375288a4f4d0191c955f4778b1940391a1c855e15e12b9a4cdf949305e3c"),
]
X = Poly([0, 1])


def positive(F, a, b, level=0):
    assert a < b and level < 24
    c = (a + b) / 2
    P = F(c + (b - c) * X)
    assert P[0] > 0, (float(c), float(P[0]))
    if sum(abs(v) for v in P.coeffs()[1:]) < P[0]:
        return 1
    return positive(F, a, c, level + 1) + positive(F, c, b, level + 1)


def upper_matrix(Y, i, j):
    return Y[min(i, j)][abs(j - i)]


def run(name, N, h, digest):
    raw = lzma.decompress((total / name / "certificate.json.xz").read_bytes())
    assert hashlib.sha256(raw).hexdigest() == digest
    a = json.loads(raw)
    assert (a["bits"], a["price_bits"], a["N"], Q(*a["h"])) == (232, 42, N, h)
    d = json.loads((here / "correction.json").read_bytes())[name]
    assert len(d["v"]) == len(d["z"]) == 39 and len(d["p"]) == 12
    assert all(type(v) is int for v in d["v"] + d["z"] + d["p"] + [d["c"], d["upper"]])
    # Divide the old test by 1024 throughout.
    scale = 2**242
    b = Q(sum(a["b"]), scale)
    c = Q(d["c"], 100000)
    C = Q(d["upper"], 100000)
    assert b >= 0 and C > 0 and c > 0
    v, z = ([Q(x, 2**150) for x in d[k]] for k in ("v", "z"))

    def times(v):
        return [
            sum(upper_matrix(a["Y"][0], i, j) * v[j] for j in range(39)) / scale for i in range(39)
        ]

    def dot(v, w):
        return sum(i * j for i, j in zip(v, w))

    V, Z = times(v), times(z)
    vv, vz, zz = dot(v, V), dot(v, Z), dot(z, Z)
    print(name, "c C", float(c), float(C), "v² v.z z²", *(round(float(x), 6) for x in (vv, vz, zz)))
    A, B = Poly([1]), X
    P = Poly()
    for k, j in enumerate(d["p"], 1):
        assert j >= 0
        P += B * Q(j, 2**40)
        A, B = B, ((14 + 2 * k) * X * B - k * A) / (14 + k)
    assert P(1) == Q(sum(d["p"]), 2**40)
    print("b P(1)", round(float(b), 10), round(float(P(1)), 6))

    def price(mid):
        out = Poly()
        for mesh, cen, p, q, w in a["tilt"]:
            assert mesh in (16, 64) and w >= 0
            d = mid * mesh - cen
            if abs(d) < 1:
                assert d != 0
                t = 1 - (mesh * X - cen) * (1 if d > 0 else -1)
                L = (p * p + q * q + 2 * p * q * X) / (2 * 64**2)
                out += t * L * Q(3 * w, 2**52)
        return out

    cap = 1 - 2 / (4 + h)
    for side, (l, r) in enumerate([(Q(-1), Q(1, 2)), (Q(1, 2), cap)]):
        t = Poly([Q(1, 2)]) if side else X
        beta = (X - t) * 8 / h
        powers = [t**i for i in range(37)]
        D = Poly()
        for k, Y in enumerate(a["Y"]):
            F = powers[: 37 - k] + [beta, beta**2]
            assert len(F) == len(Y) and all(len(row) == len(Y) - i for i, row in enumerate(Y))
            value = Poly()
            for i, row in enumerate(Y):
                inner = row[0] * F[i]
                for j, u in enumerate(row[1:], i + 1):
                    inner += 2 * u * F[j]
                value += F[i] * inner
            D += value * (1 - X**2) ** k
        D /= scale
        F = powers + [beta, beta**2]
        low = (Poly() if side else D) - c - dot(F, V)
        hi = C - P + dot(F, Z) - (1 - beta) * D
        xs = [l] + [Q(j, 64) for j in range(-63, 64) if l < Q(j, 64) < r] + [r]
        n = positive(low, l, r)
        m = sum(positive(hi - (N - 1) * price((u + w) / 2), u, w) for u, w in zip(xs, xs[1:]))
        print("side", side, "pieces for lower and upper", n, m)
    for s in (0, 1):
        lam = Q(3, 7) + Q(s, 63)
        R = (N - 2) * (c * (X - 1) - (1 - s) * vv / 4) - lam * ((C + b) * X**2 + P(1) * X)
        R += (N - X) * vz / 2 - lam * (N - X) * X * zz / (4 * (N - 2))
        assert R.degree() == 2 and R[2] < 0
        print(
            "quadratic check",
            s,
            positive(R, Q(9 * N, 13), Q(N)),
            *(round(float(R(x)), 3) for x in (Q(9 * N, 13), N)),
        )


if __name__ == "__main__":
    for row in files:
        run(*row)
    print("three certificates pass")
