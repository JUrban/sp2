"""Audit contracted a36 scalar witnesses by alternating matrix series bracketing."""
from ast import Assign, parse, literal_eval
from csv import DictReader
from decimal import Decimal
from hashlib import sha256
from pathlib import Path
from sys import argv
from time import process_time

from check import A36, P, R, ctx, witness, multipliers, polynomial, spherical_test
from check import prove_radial, weight_table

HIGH = A36 / "high"
if not __debug__:
    raise RuntimeError("Enable assertions")


def formulas():
    table = weight_table()
    for assignment in parse((HIGH/"mix.py").read_text()).body:
        if isinstance(assignment, Assign):
            key = assignment.targets[0].id
            data = literal_eval(assignment.value)
            data[0][0] = str(Decimal(str(data[0][0])) + Decimal("0.04"))
            table[key] = data
    return table


def restrict(m, v):
    """Dimension m to m-2 in the addition-kernel normalization."""
    w = [x*(2*i+m-2)/(m-2) for i,x in enumerate(v)]
    for i in reversed(range(len(v)-2)):
        w[i] += w[i+2]
    return w


def apply_euler(m, v, scale):
    """Scale t*d/dt, with entries computed by a difference recurrence."""
    w = [R(0)]*len(v)
    # (E v)_j - (E v)_{j+2} = j v_j + (m+j) v_{j+2}.
    for j in reversed(range(len(v))):
        w[j] = v[j]*j
        if j+2 < len(v):
            w[j] += (m+j)*v[j+2] + w[j+2]
    return [x*scale for x in w]


def scaled(m, v, h):
    """Bracket by consecutive even and odd partial sums once terms decrease."""
    assert h > 0 and all(x > 0 for x in v)
    total = term = v
    limit = R(2)**(-139)
    for r in range(1,201):
        next_term = apply_euler(m,term,h/r)
        if r >= 36 and r%12 == 0 and all(x < limit*y for x,y in zip(next_term,v)):
            assert all(0 <= x < y for x,y in zip(next_term[:-1],term[:-1]))
            assert next_term[-1] < term[-1] and next_term[-1] > 0
            values = [x.union(x+y) for x,y in zip(total,next_term)]
            assert all(x>0 for x in values)
            return values
        if r%2:
            total = [x-y for x,y in zip(total,next_term)]
        else:
            total = [x+y for x,y in zip(total,next_term)]
        term = next_term
    raise ArithmeticError("Series bracketing failed")


def translate(p, s):
    q = P([])
    for x in reversed(p.coeffs()):
        q = (q.left_shift(1)+q*s+x).truncate(37)
    return [q[j] for j in range(37)]


def dilate(coeff, t):
    power = R(1)
    result = []
    for x in coeff:
        result.append(x*power)
        power *= t
    return result


def certify(row, profile=False, spot=False):
    start = process_time()
    n, k = int(row["dimension"]), int(row["k"])
    stride = int(row["stride"])
    targets = row["upper"].split()
    assert 0 < len(targets) < n-6 and 2 <= stride <= 8 and stride%2 == 0
    prec = ctx.prec = 290+n//4
    s, slope = R(row["s"]), R(row["slope"])
    assert 0 < s < 1 and slope > 0
    a, _ = witness(n,k,row,s)
    if profile:
        print(n,"solve",process_time()-start)
    p = polynomial(n,k,a,multipliers(row,n,k,formulas()))
    if profile:
        print(n,"polynomial",process_time()-start)
    v = []
    mean, bits = spherical_test(n,p*P([-s,1]),v)
    jet = translate(p,s)
    if profile:
        print(n,"projections",process_time()-start,bits)
    last = (len(targets)-1)//stride*stride
    selected = {0, last} if spot else None
    covered = []
    for d in range(0,len(targets),stride):
        if selected is not None and d not in selected:
            continue
        m = n-d
        ctx.prec = prec
        lam = (-slope*d/n).exp()
        assert 0 < lam <= 1
        q = P(dilate(p,lam))
        cut = s/lam
        data = dilate(jet,lam)
        if d and selected is None:
            ctx.prec = 256
            for dim in range(m+stride,m,-2):
                v = restrict(dim,v)
            v = scaled(m,v,slope*stride/n)
            ctx.prec = prec
        if d == last and d:
            # At the last contraction, repeat every projection independently.
            independent = []
            spherical_test(m,q*P([-s,lam]),independent)
            if selected is None:
                assert len(independent) == len(v)
                assert all(x.overlaps(y) for x,y in zip(independent,v))
            else:
                v = independent
        for offset, upper in enumerate(targets[d:d+stride]):
            dim = m-offset
            value = None if offset else v[0]/lam
            margins = list(prove_radial(dim,cut,q,36,R(14),upper,value,None,data))
            assert all(margin > R("1e-18") for margin in margins)
            covered.append(dim)
        if profile:
            print(m,"cumulative",process_time()-start)
    if selected is None:
        assert covered == list(range(n,n-len(targets),-1))
    return covered


def run(path, spot=False):
    start = process_time()
    print(path.name,sha256(path.read_bytes()).hexdigest(),flush=True)
    with path.open() as stream:
        rows = list(DictReader(stream))
    seen = set()
    for row in rows:
        covered = certify(row,spot=spot)
        assert not seen.intersection(covered)
        seen.update(covered)
        print("PASS",covered[0],covered[-1],len(covered),round(process_time()-start,1),flush=True)
    if not spot:
        assert len(seen) == max(seen)-min(seen)+1
        print("TOTAL",len(seen),min(seen),max(seen),flush=True)


if __name__ == "__main__":
    for name in argv[1:]:
        run(HIGH/name)
