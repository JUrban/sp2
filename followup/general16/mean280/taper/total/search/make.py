"""Build a rational witness from numerical output for the angle test."""

from pk import eb
import numpy as np
from fractions import Fraction as Q
import hashlib, json, lzma, sys


def make(obj, h):
    n = obj["size"].item()
    assert 5000 < n < 9000
    gram = []
    # 37 projected kernels. The last two columns in each basis are
    # (8/h) times the positive part of t-1/2, and its square.
    # Convert Jacobi to powers. Store the last two columns as formal variables.
    fee = obj["fees"]
    rules = obj["rules"]
    assert np.all(fee >= 0)
    slope = Q(8, 1) / h
    rows = []
    for rule, v in zip(rules, fee):
        mesh, pos, k, p, q = rule
        if k == 0:
            p = q = 1
        elif k == 1:
            p = q = -1
        elif k == 2:
            p, q, v = 1, -1, 2 * v
        else:
            assert k == 14
        assert p * 64 == int(p * 64) and q * 64 == int(q * 64)
        rows.append((int(mesh), int(pos), int(p * 64), int(q * 64), v))
    scale = 8192
    while max(row[-1] for row in rows) * scale > 1 / 4:
        scale //= 2
    assert scale >= 256
    bits = 232
    prices = []
    for m, i, p, q, w in rows:
        number = round(float(w) * scale * 2**42)
        if number:
            prices.append([m, i, p, q, number])
    assert np.all(obj["b"] >= 0) and len(obj["b"]) == 76
    pair = [round(float(t) * scale * 2**bits) for t in obj["b"][:72]]
    for k in range(37):
        f = obj[f"F{k}"]
        d = 36 - k
        assert f.shape == (d + 3, d + 3)
        basis = np.zeros_like(f, dtype=object)
        basis[:-2, :-2] = eb.coefficients(d, k, True)
        basis[-2, -2] = basis[-1, -1] = 3**d
        L = np.rint(f * 2**112).astype(object)
        L = np.vectorize(int, otypes="O")(L)
        L = basis.T @ L
        den = 3 ** (2 * d)
        G = scale * 256 * (L @ L.T)
        gram.append(
            [
                [(G[i, j] + den // 2) // den + 50 * int(j == i) for j in range(i, d + 3)]
                for i in range(d + 3)
            ]
        )
    for k in (37, 38):
        assert np.max(abs(obj[f"F{k}"])) == 0
    return dict(
        N=n, b=pair, Y=gram, tilt=prices, h=[h.numerator, h.denominator], bits=bits, price_bits=42
    )


if __name__ == "__main__":
    data = make(np.load(sys.argv[1]), Q(sys.argv[2]))
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode("ascii")
    print("N", data["N"], "width", data["h"], "prices", len(data["tilt"]), "bytes", len(raw))
    print("uncompressed sha256", hashlib.sha256(raw).hexdigest())
    with lzma.open(sys.argv[3], "wb") as out:
        out.write(raw)
