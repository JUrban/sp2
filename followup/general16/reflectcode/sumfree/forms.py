"""Polynomial numerators for the three-variable tests."""

from base import Code, Q, sys, X as unit
from core import Poly, zonal, lcm
from flint import fmpq as Rat, fmpq_mpoly_ctx as Ctx

R = Ctx.get(["r", "s", "a"])
X, Y, Z = R.gens()
L = Q(1, 4)
H = Q(3, 2)


def rat(v):
    return Rat(v.numerator, v.denominator)


def convert(P):
    row = [(tuple(map(int, e)), int(q.p), int(q.q)) for e, q in P.terms()]
    d = lcm(*(b for _, _, b in row))
    return Poly({e: a * (d // b) for e, a, b in row}, d)


def ev(f, t):
    v = R.constant(0)
    for w in reversed(f.coeffs()):
        v = t * v + rat(w)
    return v


class Forms(Code):
    def features(self, x, i):
        v = (1 - 4 * (x - 1) / 5) ** 4 if i else (1 - (4 * x - 1) / 8) ** 8
        u = 4 * x - 5 if i else (8 * x - 5) / 3
        a = [v, v * u]
        for j in range(2, self.m if i else self.k):
            a.append(2 * u * a[-1] - a[-2])
        return a

    def ang(self, r, s, a, i, j):
        # Times (rs)^p
        x = self.features(r, i)
        y = self.features(s, j)
        u = (r + s - a) / 2
        P = R.constant(0)
        for l in range(self.p + 1):
            m = self.block(i, j, l)
            w = zonal(2 * l)
            terms = sum(t * sum(b * c for b, c in zip(row, y)) for t, row in zip(x, m))
            P += terms * sum(
                rat(w.at(2 * q)) * u ** (2 * q) * (r * s) ** (self.p - q) for q in range(l + 1)
            )
        return P

    def group(self, t):
        p = self.p
        r, s, a = X, Y, Z
        h = rat(H)
        if t < 2:
            return self.ang(r, s, h + (r + s - h) * a, t, 1)
        if t in (2, 3, 12):
            i = int(t == 3)
            f = self.ang(s, a, r, 1, 1) * r**p + self.ang(r, a, s, i, 1) * s**p
            if t != 12:
                f += self.ang(r, s, a, i, 1) * a**p
            return f
        assert 4 <= t <= 8
        b = 2 * (r + s) - a
        A = t in (4, 5, 7)
        B = t == 4
        den = (a**p if A else 1) * (b**p if B else 1)
        f = self.ang(r, s, a, 0, 0) * den
        rem = R.constant(0)
        for z, used, other in [(a, A, b**p if B else 1), (b, B, a**p if A else 1)]:
            if used:
                f += other * (self.ang(r, z, s, 0, 1) * s**p + self.ang(s, z, r, 0, 1) * r**p)
        diag = self.one(unit, 1)
        if t in (4, 5):
            rem += ev(self.cheb(1, H) + diag, a)
        if t == 6:
            rem += ev(self.cheb(H, 2), a)
        if B:
            rem += ev(self.cheb(1, H) + diag, b)
        else:
            rem += ev(self.cheb(H, 2) if t in (5, 6) else self.cheb(2, 3), b)
        return f + rem * (r * s) ** p * den


if __name__ == "__main__":
    import time

    F = Forms(sys.argv[1])
    for t in (0, 1, 2, 3, 4, 5, 6, 7, 8, 12):
        st = time.time()
        f = F.group(t)
        A = convert(f)
        print(t, f.degrees(), len(A.a), A.b.bit_length(), round(time.time() - st, 3), flush=True)
