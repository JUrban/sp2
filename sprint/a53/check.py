"""Audit graph blocks using Decimal and integer arithmetic.

The graph solver is an untrusted source of nonnegative trial vectors.
The main checker supplies rounded endpoints to test, or pass --table.
"""
from argparse import ArgumentParser
import csv
from decimal import Decimal as D, localcontext, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction
from hashlib import sha256
from math import comb, isqrt
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Enable assertions")

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'lead' / 'paths'))
import blocks  # only to suggest trials and targets


def harmonics(n, indices):
    """Upper bound degree dimensions by a positive binomial recurrence."""
    a, b = min(indices), max(indices)
    t = +D(comb(n+a-3,a))
    out = {}
    for i in range(a,b+1):
        out[i] = t*(2*i+n-2)/(n-2)
        t = t*(n+i-2)/(i+1)
    return out


def cost(n, k, v, norm):
    x = harmonics(n, [i for i,j in v])
    y = harmonics(n-2, [j for i,j in v])
    rank = D(comb(n+k-2,k) - (comb(n+k-4,k-2) if k>=2 else 0))
    total = D(0)
    # ROUND_CEILING for arithmetic, correctly rounded sqrt moved up one ulp.
    for (i,j), z in v.items():
        d = x[i]*y[j]*((i-j+1)*(i+j+n-3))/((i+1)*(i+n-3))
        total += d.sqrt().next_plus()*z
    return (total*total/norm/rank).ln().next_plus()


def ray(n,k,v,norm):
    """Lower bound by paired factors in the *undirected* weights."""
    bits = 80
    energy = 0
    for (i,j), z in v.items():
        u = i-j+1
        w = i+j+n-3
        a = 2*i+n-2
        b = 2*j+n-4
        if (i+1,j) in v:
            p = ((i-k+1)*(i+k+n-2))**2 * (i+n-3)*(i+2)
            q = u*(u+1)*w*(w+1)*a*(a+2)
            energy += z*v[i+1,j]*isqrt((p << (2*bits))//q)
        if (i,j+1) in v:
            p = ((k-j)*(j+k+n-3))**2 * (j+n-4)*(j+1)
            q = u*(u-1)*w*(w+1)*b*(b+2)
            energy += z*v[i,j+1]*isqrt((p << (2*bits))//q)
    assert energy > 0
    with localcontext() as c:
        c.rounding = ROUND_FLOOR
        return (D(2*energy)/(norm << bits)).ln().next_minus()


def packing(n, a, q, divisor):
    """Bound directly via exp(a), exp(q) and nonnegative integer powers."""
    lam = q.exp().next_minus()
    assert 0 < lam < 1
    x = (1-lam)*(n+2)/(2*n)
    product = D(1) if n%2==0 else x.sqrt().next_plus()
    e = n//2
    while e:
        if e % 2:
            product *= x
        x *= x
        e //= 2
    return a.exp().next_plus()*product*(n+2)/2/divisor


def interpolate(lo, hi, n, B, costs, rays, curvature=6):
    p, q = hi-n, n-lo
    den = (lo-5)**2
    a = (costs[0]*p+costs[1]*q)/(hi-lo) + D(B)*p*q/(2*den)
    penalty = D(curvature)*p*q/(2*den)
    with localcontext() as c:
        c.rounding = ROUND_FLOOR
        r = (rays[0]*p+rays[1]*q)/(hi-lo) - penalty
    return a, r


def log_interpolate(lo, hi, n, B, costs, rays, mode):
    """Directed log-dimension estimates. Assumes caller uses ROUND_CEILING."""
    assert 4*B <= lo-5 and min(costs)>=0 and max(rays)<=0
    if n==lo:
        return costs[0],rays[0]
    if n==hi:
        return costs[1],rays[1]
    a,b,c = (D(v-5).ln() for v in (lo,n,hi))
    with localcontext() as down:
        down.rounding = ROUND_FLOOR
        den = c.next_minus()-a.next_plus()
    assert den > 0
    p_hi = (c.next_plus()-b.next_minus())/den
    q_hi = (b.next_plus()-a.next_minus())/den
    cost = p_hi*costs[0]+q_hi*costs[1]
    with localcontext() as down:
        down.rounding = ROUND_FLOOR
        if mode=='log':
            ray = p_hi*rays[0]+q_hi*rays[1]
        else:
            assert mode=='scaled' and max(p_hi,q_hi)<1
            L = D(lo-5).sqrt().next_minus()*rays[0].exp().next_minus()
            R = D(hi-5).sqrt().next_minus()*rays[1].exp().next_minus()
            lam = ((1-q_hi)*L+(1-p_hi)*R)/D(n-5).sqrt().next_plus()
            ray = lam.ln().next_minus()
    return cost,ray


def check(row, table, divisor, mode):
    lo, hi, k = (int(row[c]) for c in ('first','last','k'))
    ranges = [tuple(map(int,s.split(':'))) for s in row['rows'].split('|')]
    assert ranges and all(0<=j<=k<=x<=y for j,x,y in ranges)
    vertices = [(i,j) for j,x,y in ranges for i in range(x,y+1)]
    assert len(set(vertices)) == len(vertices)
    B = max(i+j+4 for i,j in vertices)
    assert 2000 <= lo < hi and 3*(B-3) <= lo-4
    # The numerical part is only a way to get some vector.
    blocks.ctx.prec = 120
    u = blocks.propose(Fraction(row['trial']), *blocks.setup((lo+hi)//2,k,ranges))
    assert len(u)==len(vertices) and all(type(z)==int and z>=0 for z in u)
    norm = sum(z*z for z in u)
    assert norm>0
    v = dict(zip(vertices,u))
    costs = [D(row['cost'+c]) for c in '01']
    rays = [D(row['ray'+c]) for c in '01']
    slackA = min(a-cost(n,k,v,norm) for n,a in zip((lo,hi),costs))
    slackQ = min(ray(n,k,v,norm)-q for n,q in zip((lo,hi),rays))
    assert slackA>0 and slackQ>0, (lo,slackA,slackQ)
    ratios = []
    for method in (('linear','scaled') if mode=='both' else (mode,)):
        if table:
            goals = table
        elif method=='linear':
            from strong import baseline_values
            goals = {n:D(blocks.output(x)) for n,x in baseline_values(row)}
        else:
            from strong import values
            index = 1 if method=='log' else 2
            goals = {r[0]:D(blocks.output(r[index])) for r in values(row)}
        for n in range(lo,hi+1):
            if method=='linear':
                a,q = interpolate(lo,hi,n,B,costs,rays)
            else:
                a,q = log_interpolate(lo,hi,n,B,costs,rays,method)
            bound = packing(n,a,q,divisor)
            assert 0 < bound < goals[n] and goals[n].is_finite(), (n,bound,goals[n])
            ratios.append(bound/goals[n])
    return lo,hi,len(v),slackA,slackQ,max(ratios)


def main():
    parser = ArgumentParser()
    parser.add_argument('paths',nargs='+',type=Path)
    parser.add_argument('--table',type=Path)
    parser.add_argument('--mode',choices=('linear','log','scaled','both'),default='linear')
    args = parser.parse_args()
    divisor = D('1.885')
    table = None
    if args.table:
        with args.table.open() as f:
            table = {int(r['dimension']):D(r['upper']) for r in csv.DictReader(f)}
            assert table
    else:
        print('Checking generated numbers by method',args.mode)
    for path in args.paths:
        with path.open() as f:
            data = list(csv.DictReader(f))
        print(path,sha256(path.read_bytes()).hexdigest(),flush=True)
        results = []
        last = None
        for row in data:
            with localcontext() as c:
                c.prec = 44
                c.rounding = ROUND_CEILING
                result = check(row,table,divisor,args.mode)
            assert last is None or result[0]==last+1
            last = result[1]
            results.append(result)
            if len(results)%100==0:
                print('checked through',last,flush=True)
        print('PASS',results[0][0],last,'blocks',len(results),'vertices',sum(r[2] for r in results))
        print('min cost and ray slack, max bound/target (display rounded)',
              *(format(f(r[i] for r in results),'.20g') for f,i in [(min,3),(min,4),(max,5)]),flush=True)


if __name__ == '__main__':
    main()
