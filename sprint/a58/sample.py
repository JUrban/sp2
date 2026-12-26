"""Cross-check selected original a36 routines against the standalone calculation."""
from check import A36, R, DictReader, averages, ctx, derivative_bounds, multipliers, polynomial, witness
from math import factorial
import sys

sys.path.insert(0, str(A36))
import modal
import batch
import table
import radial

if not __debug__:
    raise RuntimeError("Enable assertions")


def overlap(x, y):
    assert x.overlaps(y) and min(x.rel_accuracy_bits(), y.rel_accuracy_bits()) > 60


def check(row):
    n, k, shift, ranges = table.unpack(row)
    upper = row["upper"].split()
    if "formula" in row:
        M, T = 36, R(14)
        values = list(batch.values(n, k, shift, ranges, row["formula"], len(upper)))
        _, original, _ = batch.angular(n, k, shift, ranges, row["formula"])
    elif "multipliers" in row:
        M, T = 32, R(12)
        polys = [c.split() for c in row["multipliers"].split("|")]
        angular = modal.modes(n, k, shift, ranges)
        bits = ctx.prec
        values = [(n, modal.proof(angular, polys))]
        ctx.prec = bits
        original = sum(modal.poly([R(c) for c in co])*R(d)*w*w
                       for co, (_,d,w) in zip(polys, angular[-1]))
    else:
        M, T = 27, R(11)
        values = [(n, table.compute(n, k, shift, ranges))]
        original = None
    assert len(upper) == len(values)
    for j, ((dim, v), target) in enumerate(zip(values, upper)):
        assert dim == n-j and table.out(v) == target and 0 < v < R(target)
    ctx.prec = 270+n//4
    s = R(shift)
    a, _ = witness(n,k,row,s)
    p = polynomial(n,k,a,multipliers(row,n,k))
    mp, _ = averages(n,s,p)
    if original is not None:
        assert original.degree() == p.degree()
        for u, v in zip(original,p):
            assert u.overlaps(v)
        q = original
        jet = []
        for j in range(M+1):
            jet.append(q(s)/factorial(j))
            q = q.derivative()
    else:
        coeff, _, _, mass = radial.setup(n,k,s,ranges)
        overlap(mp, mass)
        jet = radial.sumsq(n,k,s,coeff,M)
    q = p
    for j in range(M+1):
        overlap(q(s)/factorial(j), jet[j])
        q = q.derivative()
    # Use the same exact trigonometric degree in both implementations.
    a1, a2 = radial.shape(n,s,T,M,R(p.degree())/2,mp,jet)
    b1, b2 = derivative_bounds(n,s,p,mp,M,T)
    overlap(a1,b1)
    overlap(a2,b2)
    print("PASS", n, "degree", p.degree(), "Taylor order", M, "decimals", len(values), flush=True)


def main():
    for name, requested in (
        ("modal.csv", {279, 280, 496, 853, 1040, 1350}),
        ("certificates.csv", {3600, 3729, 3920, 4096}),
        ("batches.csv", {1351, 1352, 1355, 1358, 1500, 2000, 2698, 2699, 3000, 3456, 3800, 4096}),
    ):
        if len(sys.argv)>1 and name not in sys.argv[1:]:
            continue
        print(name, flush=True)
        with (A36/name).open() as f:
            for row in DictReader(f):
                n = int(row["dimension"])
                group = set(range(n-len(row["upper"].split())+1, n+1))
                if group & requested:
                    check(row)
                    requested -= group
        assert not requested


if __name__ == "__main__":
    main()
