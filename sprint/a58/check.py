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


def multipliers(row, n, k, formulas=None):
    if "multipliers" in row:
        polys = [P([R(c) for c in part.split()]) for part in row["multipliers"].split("|")]
        assert len(polys) == k+1
        return polys[::-1]
    if "formula" not in row:
        return [P([1])]*(k+1)
    # Construct the bivariate formula in the monomial basis.
    parts = []
    if formulas is None:
        formulas = weight_table()
    for values in formulas[row["formula"]]:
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


def spherical_test(n, F, projections=None):
    # The normalized Gegenbauer projection, divided by its strictly positive
    # coefficient on t^l. Evaluate each such linear form by a Horner recurrence.
    coeff = F.coeffs()
    degree = F.degree()
    minbits = ctx.prec
    scale = R(1)
    for l in range(degree+1):
        m = degree - (degree-l)%2
        value = coeff[m]
        for j in range(m, l, -2):
            value = coeff[j-2] + value*(j*(j-1))/((j-l)*(n+j+l-2))
        assert value > 0, (n, l, value)
        minbits = min(minbits, value.rel_accuracy_bits())
        if projections is not None:
            projections.append(value*scale)
            scale = scale*(l+1)/(n+2*l)
        if l == 0:
            constant = value
    return constant, minbits


def averages(n, s, p):
    # Integrate p, and t*p, jointly. In a split polynomial p(t)=u(t^2)+t v(t^2),
    # E(tp)=E(t^2 v(t^2)); the corresponding moments satisfy a common recurrence.
    h = p.degree()//2+1
    mp, mtp = R(0), R(0)
    for j in reversed(range(h+1)):
        ratio = R(2*j+1)/(n+2*j)
        mp = mp*ratio + p[2*j]
        mtp = mtp*ratio + (p[2*j-1] if j else 0)
    F0 = mtp - s*mp
    assert mp > 0 and F0 > 0
    return mp, F0


def derivative_bounds(n, s, p, mass, M, T, jet=None):
    """Apply the chain rule in t rather than compose truncated series."""
    N = n-1
    c = (1-s)/N
    tmax = s+4*c
    E = (T/N).exp()
    assert s-c*T*E > 0 and tmax < 1
    u0 = (1-s*s).sqrt()
    u = (1-tmax**2).sqrt()
    omega = c/u
    width = omega*T*E
    p0 = p(s)
    assert p0 > 0
    if jet is None:
        q = p
    else:
        assert len(jet) == M+1 and jet[0].overlaps(p0)
        q = P(jet)
        shifted = P([s,1])
        quadratic = shifted*shifted-1
    H0 = R(0)
    for j in range(1, M+1):
        dq = q.derivative()
        if jet is None:
            q = q.left_shift(1)*(n-1-j) + dq.left_shift(2) - dq
            value = q(s)
        else:
            q = (shifted*q*(n-1-j) + quadratic*dq).truncate(M+1-j)
            value = q[0]
        amp = abs(value)/(p0*factorial(j)*u0**j)
        if j == 1:
            linear = (1 + u0*amp)*omega/u
        else:
            H0 += amp*width**(j-2)
    # pi*c_n via c_2=1/pi, c_3=1/2, c_{m+2}/c_m=m/(m-1).
    if n%2 == 0:
        l = n//2 - 1
        pc = R(4**l)/comb(2*l,l)
    else:
        l = (n-1)//2
        pc = R.pi() * (l*comb(2*l,l)) / (4**l)
    b = p.degree()+n-2
    tail = (2*b+1)*mass*b**(M+1)*width**(M-1)/(pc*p0*u0**(n-2)*factorial(M+1))
    return linear, (H0+tail)*omega**2*u0/u


def moments(a, b):
    # Incomplete gamma integrals on [a,b] by integration by parts.
    left, right = (-a).exp(), (-b).exp()
    val, out = R(0), []
    for j in range(10):
        val = left - right + j*val
        if j >= 3:
            out.append(val/6)
        left *= a
        right *= b
    return out


def central(m, v, j):
    return sum(comb(j, k)*(-v)**(j-k)*m[k] for k in range(j+1))


def prove_radial(n, s, p, M, T, upper, mean, graph, jet=None):
    N = n-1
    U = R(upper)
    assert 0 < U < 1 and n >= 6 and 0 < s < 1 and T > 4
    mass, F0 = averages(n,s,p)
    if mean is not None:
        assert mean.overlaps(F0)
    if graph is not None:
        diag, predicted, expected = graph
        assert p(1).overlaps(diag)
        assert mass.overlaps(expected) and F0.overlaps(predicted)
    z = T*n/N
    raw = 2*(1-s)*p(1) / (F0*(1-(1+z)*(-z).exp())**2)
    raw *= ((1-s)/2)**(R(n)/2)
    # Recover a sufficient D directly from the requested decimal.
    D = (raw/U).log()*(2*N)/n + R(2)**(-85)
    assert 0 < D < 4 and 0 < raw*(-D*n/(2*N)).exp() < U
    ell, H = derivative_bounds(n,s,p,mass,M,T,jet)
    h = T/N
    E = h.exp()
    Q = (E + 1/E)/(4*N*(1-s))
    assert Q*T < 1 and ell > 0 and H > 0
    for w in (1/E, 1/E**2):
        assert (1+w*w)/2 - s*w < (1-s)*(-D/N).exp()
    m = moments(R(0),T)
    y2, y4, y6 = [3*m[j]/((j+1)*(j+3)) for j in (2,4,6)]
    for v in (R(0),D):
        one = -central(m,v,1) + Q*y2
        two = E**2*central(m,v,2) + 2*D*Q*y2 + Q**2*y4
        abs3 = central(moments(v,T),v,3)-central(moments(R(0),v),v,3)
        three = E**3*abs3 + 3*D**2*Q*y2 + 3*D*Q**2*y4 + Q**3*y6
        margin = -one - ell*two - H*three
        assert margin > 0, (n, D, margin)
        yield margin


def certify(row, profile=False):
    pilot = not ("formula" in row or "multipliers" in row)
    n, k = int(row["dimension"]), int(row["k"])
    prec = 240 + n//4
    ctx.prec = prec
    s = R(row["s"])
    start = process_time()
    a, inputs = witness(n,k,row,s)
    if profile:
        print(n, "graph", process_time()-start)
    p = polynomial(n,k,a,multipliers(row,n,k))
    if profile:
        print(n, "squares", process_time()-start)
    F = p*P([-s,1])
    constant, bits = spherical_test(n,F)
    if profile:
        print(n, "angular", process_time()-start, bits, "bits")
    M, T = (27,11) if pilot else (36,14) if "formula" in row else (32,12)
    out = {}
    for j, upper in enumerate(row["upper"].split()):
        margins = list(prove_radial(n-j, s, p, M, R(T), upper, None if j else constant,
                                   inputs if pilot else None))
        out[n-j] = (upper, bits, min(margins))
    if profile:
        print(n, "all", process_time()-start, out[n][0], out[n][2].str(8))
    return out


def check_table(path):
    start = process_time()
    raw = path.read_bytes()
    print(path.name, sha256(raw).hexdigest(), flush=True)
    rows = list(DictReader(StringIO(raw.decode("ascii"))))
    if rows and "formula" in rows[0]:
        print("coefficients.py", sha256((A36 / "coefficients.py").read_bytes()).hexdigest(), flush=True)
    out = {}
    for i, row in enumerate(rows):
        result = certify(row)
        assert result and out.keys().isdisjoint(result)
        out.update(result)
        if i%50 == 0:
            print("checking", i, row["dimension"], len(out), flush=True)
    assert len(out) == max(out)-min(out)+1
    bits = min(data[1] for data in out.values())
    tight = min(out, key=lambda n:float(out[n][2]))
    gap = R("1e-18")
    assert all(data[2] > gap for data in out.values())
    print("PASS", len(rows), "witnesses,", len(out), "dimensions", min(out), "through", max(out),
          "min projection bits", bits, "smallest observed radial margin", out[tight][2].str(6),
          "at", tight, "seconds", round(process_time()-start,1), flush=True)
    return {n: values[0] for n, values in out.items()}


if __name__ == "__main__":
    for name in argv[1:] or ["modal.csv", "batches.csv", "certificates.csv"]:
        check_table(A36/name)
