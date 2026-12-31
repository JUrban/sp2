"""Audit the new exterior densities in the unscaled monomial basis."""

from pathlib import Path
import sys

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parents[1] / "thick" / "pair"))
import audit
from audit import ctx, volume, vals, R, error, scale, coeff, recenter


from fractions import Fraction


def read():
    raw = (here / "source.txt").read_text().splitlines()
    rho = Fraction(raw[0])

    def consume(k):
        n = int(raw[k])
        a = [tuple(map(int, t.split())) for t in raw[k + 1 : k + n + 1]]
        assert n == len(a) and all(0 < u <= 5137600000 and m > 0 for u, m in a)
        assert sum(m for _, m in a) < 10**63
        return k + n + 1, a

    k, A = consume(1)
    end, B = consume(k)
    assert end == len(raw) and min(s for s, _ in A) == 760000000
    assert Fraction("0.09494592") < rho < Fraction("0.09494593")
    return A, B, rho


def certify(p, depth=0):
    # This time the target is .001 before accounting for the remainder.
    if p[0] > audit.scale // 20000 + sum(abs(x) for x in p[1:]):
        return 1, depth
    assert depth < 22
    a, b = certify(audit.recenter(p, 2, 1, 1), depth + 1)
    c, d = certify(audit.recenter(p, 2, -1, 1), depth + 1)
    return a + c, max(b, d)


def check(L, p, spectral, rho):
    X, n, ctx.prec = (40, 925, 1600) if spectral else (170, 1880, 2780)
    vol = volume(not spectral)
    src = vals(L)
    base = R(1) if spectral else R(rho.numerator) / rho.denominator

    def moment(i):
        return vol * sum(8 * t / (i + j + 8) for j, t in enumerate(p))

    norm = sum(moment(i) * t for i, t in enumerate(p)).sqrt()
    assert norm < 100000000
    print("norm", float(norm))
    upper = sum(w / (z**3 * z.sqrt()) for z, w in src) + (vol * 8).sqrt() * (norm + 1)
    far = upper * 5040 / (R.pi() * R(38 * X).sqrt()) ** 7
    print("exterior cutoff", X, "tail", float(far))
    assert far < base
    assert vol * R("1e-32") + error(n, R(676) * X / 100) * (10**13 + vol.sqrt() * norm) < R("1e-20")
    ints = []
    for i in range(n):
        S = moment(i) + sum(w * z**i for z, w in src)
        val = coeff(i, X) * S
        if not i:
            val += base
        v = val * scale
        q = int(v.lower().floor().unique_fmpz())
        assert v.abs_upper() < R("1e700") and v.rad() < 1 and v.lower() >= q
        ints.append(q)
    print("minimum > .000049 on finite interval", certify(recenter(ints, 2 * X, X + 1, X - 1)))


if __name__ == "__main__":
    assert __debug__
    A, B, rho = read()
    H, K = audit.solve(A, B, rho=rho)
    check(A, H, True, rho)
    check(B, K, False, rho)
    print("PASS")
