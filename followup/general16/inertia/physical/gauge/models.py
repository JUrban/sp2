"""Price the exterior from the previously checked spectral integral."""

from peak import (
    here,
    profiles,
    entries,
    field,
    R,
    Poly,
    ctx,
    q,
    delta,
    names,
    r,
    gamma,
    H,
    D,
    C2,
    T,
    ball,
)
from waves import Q, C1, wide
from deform import different, check


def price_vertex(j):
    a, b = check.read()
    if j == 1:
        a, b = different(a, b, 10000)
    if j == 2:
        a, b = different(a, b, 20000, here.parent / "filtered/move2.txt", Q(".02"))
    atoms = [(Q("9.5") * x, m) for x, m in b if abs(Q("9.5") * x - q) <= wide]
    assert len(atoms) == 2 and all(abs(x - q) < Q(".015") for x, m in atoms)
    M = sum(m for x, m in atoms)
    mean = sum(m * (x - q) for x, m in atoms) / M
    rms2 = sum(m * (x - q) ** 2 for x, m in atoms) / M
    assert M > Q("700.58") and abs(mean) < Q(".000002") and rms2 < Q(".000392") ** 2
    ctx.prec = 1200
    _, p, h, cap = profiles()
    U, V = map(Poly, entries())
    total = R(0)
    for x, m in atoms:
        s = ball(x)
        t = ((s / ball(q)).sqrt() - 1) / ball(delta)
        w = (-3 * (s - ball(q))).exp()
        v, e, u, l = [field(k)(s) for k in names]
        y = 2 * T * w * (U(t) - R("1e-10")) - w**2 * (V(t * t) + field("R")(0) + ball(gamma) * H**2)
        y += 2 * ball(gamma * r) * w * (h(s) + R(0, "1e-80")) - ball(r) * v * (p(s) + R(0, "1e-80"))
        y -= D * v**2 + C1 * (e - w) ** 2 + C2 * ((u - w) ** 2 + (l - w) ** 2)
        total += ball(m) * y
    # levels/score.py has proved that the full score above 1.5
    # exceeds r * cap + 192700, before removing these two atoms.
    upper = total - ball(r) * cap - 192700
    assert upper < 167000 and upper + 18300 * R(".7") < 180000
    print(
        "vertex",
        j,
        "mass",
        float(M),
        "rms",
        float(rms2) ** 0.5,
        "upper exterior price above 1.5",
        float(upper),
    )


if __name__ == "__main__":
    assert __debug__
    for j in range(3):
        price_vertex(j)
    print("PASS")
