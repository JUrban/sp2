"""Standalone scalar verification of a36 density certificates with python-flint."""
from ast import parse, literal_eval, Assign, Subscript
from csv import DictReader
from hashlib import sha256
from io import StringIO
from math import comb, factorial
from pathlib import Path
from sys import argv
from time import process_time

from flint import arb as R, arb_poly as P, ctx

if not __debug__:
    raise RuntimeError("Enable assertions")

A36 = Path(__file__).resolve().parents[1] / "a36"


def weight_table():
    # Only literal arrays of data are read. No code from the witness folder is run.
    arrays = {}
    for statement in parse((A36 / "coefficients.py").read_text()).body:
        if isinstance(statement, Assign):
            key = statement.targets[0]
            if isinstance(key, Subscript):
                arrays[literal_eval(key.slice)] = literal_eval(statement.value)
            else:
                arrays.update(literal_eval(statement.value))
    return arrays


def dimension(m, l):
    return comb(m + l - 1, l) - (comb(m + l - 3, l - 2) if l >= 2 else 0)


def witness(n, k, row, s):
    """Polynomial input generated using a symmetric LDL^T solve."""
    vertices = []
    for span in row["rows"].split("|"):
        j, a, b = map(int, span.split(":"))
        assert b >= a >= k >= j >= 0
        vertices.extend((i, j) for i in range(a, b + 1))
    # Order differs from the original Gaussian elimination.
    vertices.sort(key=lambda v: (v[0], -v[1]))
    index = {x: j for j, x in enumerate(vertices)}
    assert len(index) == len(vertices)
    dims = {}
    steps = {}

    def dim(i, j):
        if (i, j) not in dims:
            d, remainder = divmod(dimension(n, i)*dimension(n-2, j)*(i-j+1)*(i+j+n-3),
                                  (i+1)*(i+n-3))
            assert d > 0 and not remainder
            dims[i, j] = d
        return dims[i, j]

    def transition(i, j):
        if (i, j) in steps:
            return steps[i, j]
        # Doubled shifted weights in the product formula (76) with one stabilizer row.
        a, b, mu, rho = 2*i+n-2, 2*j+n-4, 2*k+n-3, n-4
        neighbors = {}
        for u, v, di, dj in ((a, b, 1, 0), (b, a, 0, 1)):
            for sign in (-1, 1):
                top = (u+sign*rho)*((u+sign)**2-mu**2)
                bottom = 2*u*(u*u-v*v)
                if v > u:
                    top, bottom = -top, -bottom
                assert top >= 0 and bottom > 0
                if top:
                    x, y = i+di*sign, j+dj*sign
                    assert x >= k >= y >= 0
                    neighbors[x, y] = (top, bottom)
        # Exact stochasticity.
        num, den = 0, 1
        for a1, b1 in neighbors.values():
            num, den = num*b1 + den*a1, den*b1
        assert num == den
        steps[i, j] = neighbors
        return neighbors

    # (T-sI) diag(D)^{-1} u = 1. Each u is the coefficient D*w.
    matrix = []
    rhs = [R(1) for _ in vertices]
    for q, x in enumerate(vertices):
        current = {q: -s/dim(*x)}
        for y, (a, b) in transition(*x).items():
            if y not in index or index[y] <= q:
                continue
            c, d = transition(*y)[x]
            assert a*d*dim(*x) == b*c*dim(*y)
            current[index[y]] = R(a)/(b*dim(*y))
        matrix.append(current)

    for q, current in enumerate(matrix):
        pivot = current.pop(q)
        assert pivot > 0 or pivot < 0
        rhs[q] /= pivot
        order = sorted(current)
        for offset, u in enumerate(order):
            a = current[u]
            rhs[u] -= a*rhs[q]
            current[u] = a/pivot
            h = matrix[u]
            for v in order[offset:]:
                # The diagonal Schur update uses the original (q,u) entry.
                h[v] = h.get(v, 0) - current[u]*(a if u == v else current[v])
    for q in reversed(range(len(vertices))):
        rhs[q] -= sum(t*rhs[r] for r, t in matrix[q].items())
        assert rhs[q] > 0
    cost = sum(rhs)
    weighted_mass = sum(x*x/dim(*v) for v, x in zip(vertices, rhs))

    # Substitute one row at a time into the polynomial expression.
    groups = [{} for j in range(k+1)]
    for (i, j), x in zip(vertices, rhs):
        groups[j][i] = P([x])
    for j in range(k, 0, -1):
        for i, g in groups[j].items():
            nb = transition(i, j-1)
            a, b = nb[i, j]
            g = g*(R(b)/a)
            dest = groups[j-1]
            dest[i] = dest.get(i, P([])) + g.left_shift(1)
            for (p, q), (c, d) in nb.items():
                if q < j:
                    dest = groups[q]
                    dest[p] = dest.get(p, P([])) - g*(R(c)/d)
    rank = dimension(n-1, k)
    return groups[0], (cost*cost*rank, rank*rank*cost, rank*rank*weighted_mass)


def multipliers(row, n, k):
    if "multipliers" in row:
        polys = [P([R(c) for c in part.split()]) for part in row["multipliers"].split("|")]
        assert len(polys) == k+1
        return polys[::-1]
    if "formula" not in row:
        return [P([1])]*(k+1)
    # Construct the bivariate formula in the monomial basis.
    parts = []
    for values in weight_table()[row["formula"]]:
        assert len(values) % 2 == 0
        g = P([])
        for j in range(len(values)//2):
            c, d = values[2*j:2*j+2]
            g += P([R(str(c)), R(str(d))]) * P([1, 0, -1])**j
        parts.append(g)
    return [sum((g*(R(r*(n+r-4))/(k*(n+k-4)))**i if i else g)
                for i, g in enumerate(parts)) for r in range(k+1)]


def check_bernstein(co, depth=0):
    """Certify a positive lower bound by the convex hull property."""
    if all(x > 0 for x in co):
        return
    assert depth < 30 and co[0] > 0 and co[-1] > 0
    left, right = [], []
    while co:
        left.append(co[0])
        right.append(co[-1])
        co = [(u+v)/2 for u, v in zip(co, co[1:])]
    check_bernstein(left, depth+1)
    check_bernstein(right[::-1], depth+1)


def polynomial(n, k, a, extra):
    """Compute each scalar square from a monomial ODE and downward recurrence."""
    m = n+2*k
    high = max(g.degree() for g in a.values())
    top = [P([]) for _ in range(high+1)]
    lead = R(1)
    for i in range(max(a)-k+1):
        if i+k in a:
            coeff = [0]*i+[lead]
            for j in range(i, 1, -2):
                coeff[j-2] = -coeff[j]*(j*(j-1))/((i-j+2)*(i+j+m-4))
            G = P(coeff)
            assert G(1).contains(1)
            for q, c in enumerate(a[i+k]):
                top[q] += G*c
        lead = lead*(2*i+m-2)/(i+m-2)
    result = P([])
    prev = [P([]) for _ in top]
    for r in reversed(range(k+1)):
        Q = extra[r]
        h = Q(P([-1, 2]))
        d = h.degree()
        assert d >= 0
        check_bernstein([sum(h[j]*comb(l,j)/comb(d,j) for j in range(l+1)) for l in range(d+1)])
        W = sum(g.left_shift(j) for j, g in enumerate(top))
        result += W*W*(Q*R(dimension(n-2, r)))
        if r:
            lam = (k-r)*(k+r+n-3)
            h = n+2*r-4
            lower = []
            for g, u in zip(top, prev):
                dg = g.derivative()
                v = (g + dg.left_shift(1)).left_shift(1) - dg
                lower.append((v*h + u*lam)*(R(1)/(h+lam)))
            prev, top = top, lower
    assert result.degree() > 0 and result(1) > 0
    return result
