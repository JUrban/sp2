"""Independent check using rational Laguerre recurrence and Arb root enclosures."""

import sys, json
from pathlib import Path
from flint import fmpq as Q, fmpq_poly as P, arb, ctx

ctx.prec = 186
X = P([0, 1])


def test(ok, *where):
    if not ok:
        raise ArithmeticError(*where)


def strict(p, left):
    test(p(left) > 0, "sign at endpoint", left)
    if min(p(X + left).coeffs()) >= 0:
        return
    roots = p.numer().complex_roots()
    test(sum(e for z, e in roots) == p.degree(), "root count")
    for z, e in roots:
        test(z.real < left or z.imag > 0 or z.imag < 0, "possible zero", left, z, e)


def polynomials(c, n):
    t = Q(n, 2)
    a = P()
    b = P([1])
    g, h = P(), P()
    for j, k in enumerate(c):
        test(type(k) is int)
        g += b * k
        h += b * (k if j % 2 == 0 else -k)
        a, b = b, ((2 * j + t - X) * b - j * a) / (j + t)
    strict(h, 0)
    return g, h(0)


def audit(path):
    w = json.loads(Path(path).read_text())
    n = w["n"]
    r = w["r"]
    typ = w["split"]
    start = w["start"]
    rad = w["chi"]
    a = w["a"]
    test((n == 16 and r in (0, 2, 4, 6)) or (n == 15 and r in (1, 3) and not rad))
    test(typ in (0, 2, 3) and rad in range(-3, 4) and a in (0, 1, 2))
    test(
        (not typ and start == 0)
        or (typ == 2 and r == 2 and start in (3, 9))
        or (typ == 3 and abs(rad) > 1 and start in (-4, -2, 2, 4, 6, 8))
    )
    test(w["both"] in (0, 1) and 0 <= w["roots"] <= 48)
    print(
        path,
        "dimension",
        n,
        "nullity",
        r,
        "a",
        a,
        "mod 3",
        rad,
        "second sum",
        typ,
        start,
        "root cap",
        w["roots"],
        "both",
        w["both"],
    )
    data = [polynomials(z, n) for z in w["Z"]]
    h2 = 4 if typ == 2 else 1
    h3 = 3 ** (abs(rad) - 1) if typ == 3 else 1
    h = h2 * h3
    G, H = data.pop(0)
    if typ:
        u, H = data.pop(0)
        extra = (u - G) / h
        G += extra
    else:
        extra = P()
    W, v = data.pop(0)
    H += Q(a * h2, 2**n) * v
    F = W
    if w["both"]:
        w2, v2 = data.pop(0)
        W += w2
        F -= w2
        H += Q((2 - a) * h2, 2**n) * v2
    F *= Q(h2, 2 ** ((n + r) // 2))
    if rad:
        (j0, v0), (j1, v1), (j2, v2) = data
        H += Q(3 * h3, 3**16) * v0
        J = j0 + j1 + j2
        if abs(rad) == 2:
            C = [j2 - j1, j0 - j2, j1 - j0]
        else:
            C = [3 * j - J for j in (j0, j1, j2)]
        fac = Q(h3 if rad > 0 else -h3, 6561 if abs(rad) == 1 else 19683)
        C = [fac * p for p in C]
    else:
        test(not data)
        J = P()
        C = [P()] * 3
    print("All transforms PASS")
    # C is the signed ternary contribution, already with the subtraction.
    base = [G + C[i % 3] + (F if i % 2 else -F) for i in range(6)]

    def val(t, out=False):
        first = extra if out else base[(t // 6) % 6]
        terms = [(1, first)]
        if not out or typ == 2:
            terms.append((4, W))
        if not out or typ == 3:
            terms.append((9, J))
        return sum(arb(g(t * l)) * arb(Q(-t * l, 2)).exp() for l, g in terms)

    edge = 1050
    for i in range(12, edge, 6):
        test(val(i) < 0, "first sum", i)
    if typ:
        for i in range(abs(start), edge, 2 if start < 0 else 6):
            test(val(i, True) < 0, "second sum", i)
        strict(-extra, edge)
    for p in base:
        strict(-p, edge)
    strict(-W, 4 * edge)
    if J:
        strict(-J, 9 * edge)
    height = val(0)
    if w["roots"]:
        test(val(6) > 0)
        height += w["roots"] * val(6)
    test(H > 0 and height > 0)
    d = (2 * arb.pi() / 3) ** n * (arb(H) / height) ** 2
    print("All physical signs PASS, determinant lower bound", d.str(16), flush=True)
    return d


if __name__ == "__main__":
    for f in sys.argv[1:] or sorted(Path(__file__).parent.glob("*.json")):
        audit(f)
