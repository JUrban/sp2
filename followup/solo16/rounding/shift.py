from projection import Q, q, LO, HI, fac, Path, require, json, Poly, X, V, U, H, N, R, interval
from partner_check import radial, ray

here = Path(__file__).parent


def fourier(paper=False):
    a = q("9.86960440108")
    require(a < LO**2)
    if paper:
        count, excess, limit, D = 2130, Q(7, 2), 620, Q(159, 10)
        require(32 * HI**2 * H * excess / 4 < 100)
    else:
        count, excess, limit, D = N, R, 550, q("15.95")
        require(LO**8 / fac(8) > D * q("0.014743902978020"))
    # Subgroups, with coefficients from the earlier character exclusion.
    for i, cut, lim in [(2, V, 1479), (3, U, 1349)]:
        z = json.loads((here.parent / "characters" / f"index{i}.json").read_text())
        require(all(type(j) == int for j in z))
        f, g = radial(z)
        rays = [ray(f(1 + X)), ray(-g(a * cut / 16 + X))]
        require(f(1) > 0 and g(0) > 0)
        # Need f(1+x) >= f(1)*(1-8x)*exp(8x), 0<=x<=1/8.
        # Remove zero at the origin and use 1-e^t(1-t) >= t^2/2.
        need = f(1 + X) - f(1) * (1 - 32 * X**2)
        require(need[0] == 0)
        pieces = interval(Poly(need.coeffs()[1:]), 0, Q(1, 8))
        eneg = sum(Q((-8) ** j, fac(j)) for j in range(100))
        require(eneg > 0 and (HI / 2) ** 8 * g(0) / (D * i) - f(0) < 2 * lim * f(1) * eneg)
        require(lim + 8 * excess < count - limit)
        print("Index", i, "rays", rays, "slope cells", pieces, "before excess", lim)
    w = json.loads((here / "shift.json").read_text())
    require(all(type(v) == int for v in [*w["f"], *w["g"], w["scale"]]))
    scale = w["scale"]
    require(scale > 0)
    f, F = radial(w["f"])
    g, G = radial(w["g"])
    print(
        "Shift rays",
        ray(-F(3 * a / 64 + X)),
        ray(-G(a / 20 + X)),
        ray((g + f)(1 + H + X)),
        ray((g - f)(1 + H + X)),
    )
    E = Poly([Q(8**j, fac(j)) for j in range(110)])
    err = Q(10**110, fac(110)) / (1 - Q(10, 111))
    A = Q(scale, 2) * (1 - (X - 1) / H)
    print(
        "Shift ramp", interval(g + f - A * (E + err), 1, 1 + H), interval(g - f + A * E, 1, 1 + H)
    )
    require(G(0) > 0)
    floor = count + (g(0) + f(0) - (HI / 2) ** 8 * G(0) / D) / scale
    print("Shift lower bound", int(floor))
    require(floor > (480 if paper else 450))


if __name__ == "__main__":
    fourier()
