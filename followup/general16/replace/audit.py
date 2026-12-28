"""Second check using python-flint. Does not import the primary checkers."""

from pathlib import Path
from flint import fmpq as Q, fmpq_poly as Poly, ctx

if not __debug__:
    raise RuntimeError("Enable assertions")
ctx.prec = 100
base = Path(__file__).resolve().parent
X = Poly([0, 1])
P, *rows = [tuple(map(int, s.split())) for s in (base / "data.txt").read_text().splitlines()]
p = Poly([Q(z, 10**9) for z in P])
a, b, c = [Q(z, 10**10) for z in (302000, 17500, 359000)]
L = Q(123, 125)
count = 0


def positive(f, l, r):
    global count
    assert f(l) > 0 and f(r) > 0 and l < r
    roots = f.complex_roots()
    for x, _ in roots:
        assert 0 not in x.imag or x.real < l or x.real > r
    assert sum(m for _, m in roots) == f.degree()
    count += 1


def radial():
    out = [Poly([]), Poly([]), Poly([])]
    tails = [Q(0)] * 3
    for k, i, j, l in rows:
        assert k > 0 and i > 0 and i * l >= j * j
        arg = Q(-k * k, 40**2 * 4)
        f = Poly([1])
        u = Q(1)
        for t in range(1, 103):
            u *= arg / (t * (t + 7))
            f += u * X**t
        assert abs(arg) * 81 < 103 * 110
        for s, w in enumerate((i, j, l)):
            w = Q(w, 10**10)
            out[s] += w * f
            tails[s] += abs(w) * 5040 * Q(80, 9 * k) ** 7
            assert abs(w * u) * 81**102 < Q(1, 10**16)
    assert len(rows) <= 20 and all(t < k for t, k in zip(tails, (a, b, c)))
    eps = Q(1, 10**14)
    f, g, h = out
    positive(g - p(4 - X) - eps, 0, 4)
    positive(a - f - eps, 4, 81)
    positive(b + g - eps, 4, 81)
    for t in range(4, 82, 2):
        assert h(t) + eps < c
    assert f(0) == Q(8063755817, 10**10)
    assert h(0) == Q(7773831879, 10**10)
    m = 0
    while L > m * b and (L - m * b) ** 2 > (f(0) + (m - 1) * a) * (h(0) + (m - 1) * c):
        m += 1
    assert m == 5522
    print("first inconclusive size by this test", m)
    for m in (5000, 5500):
        v = m * (f(0) - a) * (h(0) + (m - 1) * c)
        u = (L - b * m) ** 2 - m * a * (h(0) + (m - 1) * c)
        print(m, "can insert at most", (v / u).floor())


def project(t0, t1, s, r):
    hi = Q(2) if s == 4 else Q(1414214, 10**6)
    if t0 > 0:
        hi = min(hi, Q(s, 2) / t0)
    # Compare directly with both endpoint values of each concave deficit.
    forms = [[4 - s - t * t + sign * 2 * t * X for t in (t0, t1)] for sign in (-1, 1)]
    cuts = {Q(0), hi}
    for l, h in forms:
        for j in (l, h, l - h):
            if j[1] and 0 < -j[0] / j[1] < hi:
                cuts.add(-j[0] / j[1])
    cuts = sorted(cuts)
    q = Poly([Q(z, 10**10) for z in r])(X * X)

    def lower(u):
        z = -q
        for l, h in forms:
            j = min((l, h), key=lambda f: f(u))
            # If t0=0 and s=4 the positive side may approach zero but never equals
            # zero for 0<t<=t1 and u>t1/2.
            if j(u) > 0 or (t0 == 0 and l.is_zero() and h(u) > 0):
                z += p(j)
        return z

    for u in cuts:
        assert lower(u)(u) > 0
    for l, r in zip(cuts, cuts[1:]):
        positive(lower((l + r) / 2), l, r)


def projection():
    assert 32 * p(2) > L and all(x >= 0 for x in P)
    low = {"V": Q(100), "B": Q(100)}
    last = {"V": Q(0), "B": Q(0)}
    for row in (base / "moments.txt").read_text().splitlines():
        tag, a, b, *r = row.split()
        l, h = Q(int(a), 10**6), Q(int(b), 10**6)
        assert l == last[tag] and h > l
        last[tag] = h

        def dot(t, w):
            assert len(t) == len(w)
            return sum(Q(int(v), 10**10) * x for v, x in zip(t, w))

        r = list(map(int, r))
        if tag == "B":
            project(l, h, 4, r)
            val = p(4 - h * h) + dot(r, [2160, 540, 360, 360])
        else:
            assert tag == "V"
            project(l, h, 2, r[:3])
            project(l, h, 4, r[3:])
            val = min(
                dot(r, [16, 2, 4 * t, 1920, 480, 336 - 96 * t, 360 - 240 * t])
                for t in (Q(1, 16), Q(1))
            )
        assert val > L
        low[tag] = min(low[tag], val)
    assert all(t * t >= 2 for t in last.values())
    print("projected lower bounds", [(i, (u * 10**10).floor()) for i, u in low.items()])
    print("strict polynomial tests", count)


if __name__ == "__main__":
    radial()
    projection()
