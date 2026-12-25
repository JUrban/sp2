"""Interval proof of the one-shell cyclic inequality with cached translations."""

from flint import arb, arb_poly, fmpq as Q


def verify_triangles(polynomial, knots, values, segments):
    pieces = list(segments(knots, values))
    angular = arb_poly(polynomial)
    expansions = {}
    grid = 1 << 13

    def angle(t):
        # The nearest grid point is a choice of Taylor center only.
        index = round(float(t.mid()) * grid)
        if index not in expansions:
            center = arb(Q(index, grid))
            shifted = angular(arb_poly([center, 1]))
            expansions[index] = center, shifted, shifted.derivative()
        center, p, derivative = expansions[index]
        difference = t - center
        return p(difference), derivative(difference)

    stack = [
        (l, r, a, b, p, q, h, k, 0)
        for l, r, p, q in pieces
        for a, b, h, k in pieces
        if l < b
    ]
    accepted = 0
    while stack:
        l, r, a, b, p, q, h, k, depth = stack.pop()
        if l >= b:
            continue
        r = min(r, b)
        a = max(a, l)
        xm, zm = arb((l + r) / 2), arb((a + b) / 2)
        xr, zr = arb((r - l) / 2), arb((b - a) / 2)
        x, z = xm + arb(0, xr), zm + arb(0, zr)
        U, W = 1 + x, 1 + z
        u, w = U.sqrt(), W.sqrt()
        t = (1 + x - z) / (2 * u)
        alpha = (1 + z - x) / (2 * w)
        beta = (1 + x + z) / (2 * u * w)
        T, Tp = angle(t)
        L, Lp = angle(alpha)
        H, Hp = angle(beta)
        f = (-(h + k * z)).exp()
        g = (p + q * x - h - k * z).exp()
        if T + g * L + f * H < 0:
            accepted += 1
            continue
        # On the part of the rectangle with x <= z, both weights belong to
        # [0, 1]. In particular a negative angular term can be dropped.
        gp = min(g.upper(), arb(1)) * max(L.upper(), arb(0))
        fp = min(f.upper(), arb(1)) * max(H.upper(), arb(0))
        if T + gp + fp < 0:
            accepted += 1
            continue

        ax, tz = -1 / (2 * w), -1 / (2 * u)
        tx, az = -tz - t / (2 * U), -ax - alpha / (2 * W)
        bx = 1 / (2 * u * w) - beta / (2 * U)
        bz = 1 / (2 * u * w) - beta / (2 * W)
        dx = Tp * tx + g * (Lp * ax + q * L) + f * Hp * bx
        dz = Tp * tz + g * (Lp * az - k * L) + f * (Hp * bz - k * H)
        ex, ez = abs(dx) * xr, abs(dz) * zr

        um, wm = (1 + xm).sqrt(), (1 + zm).sqrt()
        center = (
            angle((1 + xm - zm) / (2 * um))[0]
            + (p + q * xm - h - k * zm).exp() * angle((1 + zm - xm) / (2 * wm))[0]
            + (-h - k * zm).exp() * angle((1 + xm + zm) / (2 * um * wm))[0]
        )
        if center + ex + ez < 0:
            accepted += 1
            continue
        assert center < 0 and depth < 65, (xm, zm, center, depth)
        if ex.upper() > ez.upper():
            m = (l + r) / 2
            stack.extend([(l, m, a, b, p, q, h, k, depth + 1),
                          (m, r, a, b, p, q, h, k, depth + 1)])
        else:
            m = (a + b) / 2
            stack.extend([(l, r, a, m, p, q, h, k, depth + 1),
                          (l, r, m, b, p, q, h, k, depth + 1)])
    return accepted
