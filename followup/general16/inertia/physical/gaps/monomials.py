"""Audit the new exterior densities in the unscaled monomial basis."""

from pathlib import Path
import sys

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parents[1] / "thick" / "pair"))
import audit
from audit import ctx, volume, vals, R, error, scale, coeff, recenter


def modified():
    A, B = audit.read()
    changes = list(map(int, (here / "adjust.txt").read_text().split()))
    assert len(changes) == 12
    V = [
        (s * 8000000, m * 10**44)
        for s, m in [(20, 170422), (21, 1188018), (24, 2843420), (26, 501579)]
    ]
    V += [(s, m + (changes[j] if j < 12 else 0)) for j, (s, m) in enumerate(B)]
    assert sum(m for s, m in V) < 10**63
    assert all(0 < s <= 7600000 * 676 and m > 0 for s, m in V)
    return A, V


def certify(p, depth=0):
    # This time the target is .001 before accounting for the remainder.
    if p[0] > audit.scale // 1000 + sum(abs(x) for x in p[1:]):
        return 1, depth
    assert depth < 22
    a, b = certify(audit.recenter(p, 2, 1, 1), depth + 1)
    c, d = certify(audit.recenter(p, 2, -1, 1), depth + 1)
    return a + c, max(b, d)


def check(L, p, spectral):
    X, n, ctx.prec = (40, 925, 1600) if spectral else (170, 1880, 2780)
    vol = volume(not spectral)
    src = vals(L)
    base = R(1) if spectral else R(9484) / 100000

    def moment(i):
        return vol * sum(8 * t / (i + j + 8) for j, t in enumerate(p))

    norm = sum(moment(i) * t for i, t in enumerate(p)).sqrt()
    assert norm < 62000000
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
    print("minimum > .00099", certify(recenter(ints, 2 * X, X + 1, X - 1)))


if __name__ == "__main__":
    assert __debug__
    A, B = modified()
    H, K = audit.solve(A, B)
    check(A, H, True)
    check(B, K, False)
    print("PASS")
