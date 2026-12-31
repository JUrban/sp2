"""Area outside the band, broadening the main peak and varying all four companions."""

from band import *
import values
from values import cE, cR, cG, exterior_costs, start, data
from six import *
from deform import counts

left, right = (center - width) ** 2, (center + width) ** 2


def model(v):
    aa, atoms = data(v)
    _, V = check.finite(aa, atoms)
    ctx.prec = 1024
    h = list(counts.coefficients(atoms, V))
    assert sum(w for x, w in aa if x == 1) == 6800
    for k, j in [(Q(1, 8), 7040), (Q(3, 20), 7045), (Q(1, 5), 7070)]:
        m = [counts.count(aa, h, k, p) for p in (1, 2, 3)]
        f = (90 * m[0] - 26 * m[1] - m[2]) / 63
        assert m[0] < f < j
        print(v, k, "linear and cubic", m[0].str(10), f.str(10))
    ctx.prec = 3000
    f, z, _, cap = values.physical_terms()
    fields = list(map(field, names))
    external = R(exterior_costs[v]) + R(0, ".001")
    full = R(0)
    weight = R(0)
    mean = R(0)
    companions = R(0)
    for s, m in atoms:
        s *= start
        assert s < values.end
        m = ball(m)
        if left <= s <= right:
            assert s in points
            x = score(s)
            full += m * ball(x)
            if s in points[2:4]:
                weight += m
                mean += m * ball(s - q)
            else:
                companions += m * ball(x)
        else:
            y, e, u, l = [g(ball(s)) for g in fields]
            external += m * (
                ball(r) * y * (f(ball(s)) + R(0, values.error))
                + ball(cR) * y**2
                + ball(cE) * e**2
                + ball(cG) * (u**2 + l**2)
            )
    print(v, "external", external.str(10), "mass", weight.str(10), "mean", (mean / weight).str(10))
    print(
        "full",
        full.str(12),
        "companions",
        companions.str(12),
        "cap",
        cap.str(12),
        "slack",
        (full - external - cap).str(10),
    )
    assert cap < 5357312
    assert external - companions < 298078
    assert weight > R("696.75") and abs(mean) < R(".000002") * weight
    assert full - external - cap > 41796
    for a, b in [(".00005", ".005"), (".0001", ".0045"), (".0002", ".004")]:
        lower = weight * ball(8177 - 60000 * Q(a) - 2100000 * Q(b) ** 2) + companions
        assert lower - external - cap > 3000
        print(a, b, "remaining", (lower - external - cap).str(10), flush=True)


if __name__ == "__main__":
    assert __debug__
    for v in [3, 0, 1, 2]:
        model(v)
    print("PASS")
