"""Independent angular proof, with signed cosines and boxes in a polynomial ring."""

from pathlib import Path
import sys, json

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / "kissing"))
from cross import (
    QQ,
    I,
    R,
    X,
    Y,
    Z,
    kernel,
    positive,
    ok,
    verify,
    scalar,
    at,
    chebyshevt,
    s,
    basis_transform,
)


def tests(w, H):
    r = w["r"]
    ok(2 <= r <= 5)
    b = w["b"]
    u = w["u"]
    v = w["v"]
    q = w["q"]
    lam = w["lam"]
    ok(q > 0)
    ok(len(b) == 3 and min(b) >= 0 and all(type(i) is int for i in u + v + b + [q, lam]))
    # Add zero rows to the matrices to use the degree-ten kissing kernel.
    B = []
    ok(len(w["M"]) == 5)
    for k, Gram in enumerate(w["M"]):
        d = (6, 5, 7, 5, 6)[k]
        pos = list(range(r + 1 - (k % 2)))
        if k == 0:
            pos = list(range(r)) + [d - 1]
        if k == 2:
            pos.append(d - 1)
        ok(
            len(Gram) == len(pos)
            and all(len(row) == len(pos) and all(type(y) is int for y in row) for row in Gram)
        )
        positive(Gram)
        M = [[0] * d for _ in range(d)]
        for i, row in zip(pos, Gram):
            for j, h in zip(pos, row):
                M[i][j] = h
        B.append(M)
    C = [basis_transform(chebyshevt(k, s)) for k in range(max(len(u) * 2, len(v)))]

    def cost(a, g):
        if g:
            return u[-1] * I
        return sum(y * at(p, 2 * a / H) for y, p in zip(u[:-1], C[::2]))

    def V(a, g, sign):
        # Called only in the contact orbits, with the sign of 4|a|-1 supplied.
        if g:
            return R.zero
        if not a:
            return v[-1] * I
        return sum(
            y * (sign * I if i == 1 else at(C[i], (4 * a - 1) / (2 * H - 1)))
            for i, y in enumerate(v[:-1])
        )

    def edge(a, g):
        return (
            kernel(a, a, I, g, g, B)
            + sum(t * at(p, a) for p, t in zip(scalar, b))
            + q * g * I
            + cost(a, g)
            - lam * I
        )

    def order(a, b, c, ma, mb, mc):
        return -(n - 2) * kernel(a, b, c, ma, mb, B) - edge(a, ma)

    def tri(a, b, c, i, j, k):
        return order(a, b, c, i, j, k) + order(b, c, a, j, k, i) + order(c, a, b, k, i, j)

    L = I / 2
    for n in (w["n0"], w["n1"]):
        exc = tri(-L, -L, -L, 1, 1, 1) + 3 * (n - 2) * q * I
        ok(exc.is_ground and exc[(0, 0, 0)] > 0)

        def share(a, b, i, j, av, bv):
            extra = j * av + i * bv
            return (tri(a, b, -L, i, j, 1) - (n - 2) * extra) / (1 + i + j)

        def group(a, b, c, i, j, k, av=R.zero, bv=R.zero, cv=R.zero):
            return share(a, b, i, j, av, bv) + share(b, c, j, k, bv, cv) + share(c, a, k, i, cv, av)

        end = group(R.zero, L, -L, 0, 1, 1, V(R.zero, 0, 0))
        ok(end.is_ground and end[(0, 0, 0)] > 0)
        # In a group with two ordinary arguments summing to one half,
        # their sign jumps cancel, also at the central point.
        a = (1 - H) / 2 + X * (2 * H - 1) / 4
        yield n, "two", group(a, L - a, -L, 0, 0, 1, V(a, 0, -1), V(L - a, 0, +1))
        A = H * X / 2
        D = H * (1 - X) * Y / 2
        yield n, "one", group(A, D, -A - D, 0, 0, 0)
        p = tri(H * X / 2, H * Y / 2, H * Z / 2, 0, 0, 0)
        yield n, "cube", p
        # The negative cube is clipped by X+Y+Z<=2/H.
        # The outer slab ends at k=2/H-2. Then divide at Y=1+k-X.
        k = 2 / H - 2
        w = 1 - k
        yield n, "slab", p.compose({X: k * X, Z: -Z})
        yield n, "prism", p.compose({X: k + w * X, Y: (1 - w * X) * Y, Z: -Z})
        yield (
            n,
            "corner",
            p.compose({X: k + w * X, Y: 1 - w * X * (1 - Y), Z: -(1 - w * X * Y) * Z}),
        )


def main(path):
    D = json.loads(path.read_text())
    beta = QQ(*D["beta"])
    ok(QQ(7, 10) <= beta < 1)
    D = D["records"]
    ok([(i["n0"], i["n1"]) for i in D] == [(1100, 2100), (2101, 2160)])
    for d in D:
        for n, k, p in tests(d, 1 - beta / 4):
            print(n, k, verify(p), flush=True)
    print("Independent contact and box checks PASS")


if __name__ == "__main__":
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else here / "joint.json")
