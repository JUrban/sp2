"""Audit directed and rounded solvers against exact, independently built matrices."""

from fractions import Fraction
from functools import lru_cache
from math import isqrt, prod
from pathlib import Path
import sys

from flint import fmpq as Q, fmpq_mat, arb, ctx

if not __debug__:
    raise RuntimeError("Enable assertions")
sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "lead" / "paths"))
import verify
import fast


@lru_cache(None)
def weyl(n, weight):
    # General SO(n) root product, omitting only pairs with both weights zero.
    rank = n // 2
    rho = [n - 2 * a for a in range(1, rank + 1)]
    h = [x + 2 * l for x, l in zip(rho, weight + (0,) * (rank - len(weight)))]
    result = Q(1)
    for a in range(len(weight)):
        if n % 2:
            result *= Q(h[a], rho[a])
        result *= Q(
            prod(h[a]**2 - h[b]**2 for b in range(a + 1, rank)),
            prod(rho[a]**2 - rho[b]**2 for b in range(a + 1, rank)),
        )
    assert result.q == 1
    return int(result.p)


def residues(n, k, i, j):
    # Twice the eigenvalues of B and of its compression, after allowing
    # matched fake factors when (i,j) lies on the boundary.
    a = 2 * i + n - 2
    b = 2 * j + n - 4
    roots = {a: (i+1, j), -a: (i-1, j), b: (i, j+1), -b: (i, j-1)}
    minor = [2*k+n-4, 2-n-2*k, 4-n]
    return {v: Q(prod(z-u for u in minor), prod(z-u for u in roots if u != z))
            for z, v in roots.items()}


def test_vertices():
    checks = 0
    for n in range(6, 24):
        for i in range(11):
            for j in range(i + 1):
                d = weyl(n, (i, j))
                assert d == next(verify.dimensions(n, [(i, j)]))
                for k in range(j, i + 1):
                    probs = residues(n, k, i, j)
                    assert probs == {v: Q(a,b) for v,a,b in verify.transitions(n,k,i,j)}
                    assert sum(probs.values()) == 1
                    for (u,v), p in probs.items():
                        assert p >= 0 and bool(p) == (u >= k >= v >= 0)
                        if p:
                            assert d*p == weyl(n,(u,v))*residues(n,k,u,v)[i,j]
                    checks += 1
    print(checks, "vertices checked")


def case(n, k, ranges, s):
    nodes = [(i,j) for j,a,b in ranges for i in range(a,b+1)]
    # Do not sort. This also checks consistency under reordering.
    matrix = [residues(n,k,*u) for u in nodes]
    dims = [weyl(n,u) for u in nodes]
    d = weyl(n-1,(k,))
    assert dims == list(verify.dimensions(n,nodes))
    count = len(nodes)
    T = fmpq_mat([[row.get(u,0) for u in nodes] for row in matrix])
    s = Q(s)
    B = T - fmpq_mat([[s * (i == j) for j in range(count)] for i in range(count)])
    w = B.solve(fmpq_mat([[1]] * count))
    v = [w[i,0] for i in range(count)]
    assert min(v) > 0
    energy = sum(dims[i]*v[i]*B[i,j]*v[j] for i in range(count) for j in range(count))
    norm = sum(x*y for x,y in zip(dims,v))
    assert norm == energy
    A2 = ((1-s) * norm**2 / (d * energy))**2
    pack2 = (2/(1-s))**(-n) / (1 - max(0, 2*s-1)**n)**2
    interval = verify.bound(n,k,str(s),ranges)
    ctx.prec = 600
    assert (interval**2).contains(arb(A2 * pack2))

    # Fast prover. Check each square root floor and both numerator and
    # denominator. A 260-bit integer bracket encloses each sqrt(D_i).
    ctx.prec = 130
    root, edge = fast.setup(n,k,ranges)
    rat = Fraction(str(s))
    v = fast.propose(rat,root,edge)
    cert = fast.certify(n,k,rat,root,edge,v)
    scale = 2**260
    floorD = [isqrt(x*scale**2) for x in dims]
    low = Q(sum(x*y for x,y in zip(floorD,v)),scale)
    high = low + Q(sum(v),scale)
    assert low > 0
    qform = -s * sum(x**2 for x in v)
    for i in range(count):
        for j in range(i):
            product = T[i,j] * T[j,i]
            a = edge.get((j,i),0)
            assert Q(a,2**60)**2 <= product < Q(a+1,2**60)**2
            qform += Q(2*a*v[i]*v[j],2**60)
    assert qform > 0
    ctx.prec = 600
    for total in (low,high):
        assert (cert**2).contains(arb(((1-s)*total**2/(d*qform))**2*pack2))
    print("n =", n, "k =", k, "nodes =", count, "s =", s, "checked both solvers")


if __name__ == "__main__":
    test_vertices()
    case(6,0,[(0,0,3)],"18/25")
    case(7,1,[(1,1,2),(0,1,4)],"31/50")
    case(6,2,[(2,2,5),(0,2,5),(1,3,6)],"79/100")
    case(10,1,[(0,1,3),(1,1,2)],"1/2")
    case(11,0,[(0,0,1)],"3/10")
    case(97,3,[(2,12,16),(1,12,18),(0,12,19)],"11/20")
    case(1000,12,[(1,136,140),(0,134,141)],"337/625")
    case(4096,62,[(1,626,629),(0,624,630)],"27147/50000")
