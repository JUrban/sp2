"""Cross-check the radial proofs with Taylor bounds after removing the Gaussian."""
import csv
from fractions import Fraction
from hashlib import sha256
import json
import sys
import time
from flint import fmpq as Q, fmpq_poly as P, fmpq_mat as Matrix, arb, arb_poly as A, ctx
from caps import HERE, ROOT, SP, rows

if not __debug__:
    raise RuntimeError("Enable assertions")

POWER = SP.parent/'verifications/general51_jointp6_20261117/geometry/dim51/frozen.json'
SPRINT = HERE.parent
with (SPRINT/'a18/baseline.csv').open() as f:
    PRIOR = {int(r['dimension']): r['density_strict_upper'] for r in csv.DictReader(f)}
with (ROOT/'bounds/results.csv').open() as f:
    PRIOR.update({int(r['n']):r['upper'] for r in csv.DictReader(f)})


def decimal(s):
    v = Fraction(s)
    return Q(v.numerator,v.denominator)


def loaded(path):
    return json.loads(path.read_bytes())


def witness(n):
    path = SPRINT/('a09' if n<49 else 'a18')/'certificates'/f'd{n}.json'
    raw = path.read_bytes()
    record = json.loads(raw)
    assert record['n' if n<49 else 'dimension']==n
    return record,sha256(raw).hexdigest()


def kernel(n,record):
    if n==51:
        return loaded(POWER)
    if n<=48:
        folder = 'compact_profiles_20261212' if n<=12 or n==16 else 'two_shells_20261225'
        source = loaded(SP/folder/'certificates'/f'd{n}.json')
        assert source['dimension']==n
        return {key:record.get(key,source.get(key)) for key in
                ('knots','phi','gegenbauer','split','between','long','middle',
                 'first','middle_cross','outer_cross')}
    path = ROOT/('high' if n<=96 else 'beyond' if n<=128 else 'far')
    source = loaded(path/'certificates'/f'd{n}.json')
    if n<=96:
        if 'kernel' in source:
            source = source['kernel']
        else:
            source = loaded(SP/'two_shells_20261225/certificates'/f'd{n}.json')
    assert source['dimension']==n
    return source


def shell_data(n,k):
    c = list(map(Q,k['gegenbauer']))
    assert len(c)>1 and c[0]==1 and min(c)>=0
    bounds = []
    data = {(0,0):c}
    if 'first' in k and k['first'] is not None:
        bounds=[k['first'],k['split']]
        for idx,key in [((0,1),'middle_cross'),((1,1),'middle'),((0,2),'between'),
                        ((1,2),'outer_cross'),((2,2),'long')]:
            data[idx] = list(map(Q,k[key]))
    elif 'split' in k:
        bounds=[k['split']]
        if n<49:
            data[0,1],data[1,1] = [list(map(Q,k[key])) for key in ('between','long')]
        else:
            weights = list(map(Q,k['w']))
            assert len(weights)==len(c)
            data[0,1] = [a*b for a,b in zip(c,weights)]
            data[1,1] = [a*Q(k['k'])**2 for a in c]
    nodes = [Q(t)+1 for t in k['knots']]
    values = list(map(Q,k['phi']))
    assert len(nodes)==len(values)>=2 and nodes[0]==1 and nodes[-1]<2 and values[0]==0
    assert all(a<b for a,b in zip(nodes,nodes[1:]))
    slopes = [(f-e)/(b-a) for a,b,e,f in zip(nodes,nodes[1:],values,values[1:])]
    assert slopes==sorted(slopes) and min(slopes)>=0
    assert all(type(i) is int and 0<i<len(nodes)-1 for i in bounds)
    assert bounds==sorted(set(bounds))
    return nodes,values,slopes,bounds,data


def counts(n,record):
    if n>=49:
        return []
    prior = loaded(ROOT/'bounds/certificates'/f'd{n}.json')
    assert prior.get('extra',[])==record.get('extra',[])
    info = [(1/(2*(1-Q(k['cap']))),k['count']) for _,k in rows(n)]
    if n==9:
        assert not info
        info = [(Q(1003012,10**6)**2,373)]
    info.sort()
    signature = sha256(json.dumps([(str(t),v) for t,v in info]).encode()).hexdigest()
    assert f'{n}D count list PASS {signature}' in (HERE/'caps.log').read_text().splitlines()
    costs = list(map(Q,record['costs']))
    assert len(costs)==len(info) and all(c>=0 for c in costs)
    return [(t,b,c) for (t,b),c in zip(info,costs)]


def radial(n,z):
    # L_j(s)/L_j(0) = sum_k binom(j,k) (-s)^k / (n/2)_k.
    f = P(z)
    p = f(P([1,-1]))
    h = f(P([-1,1]))
    denominators = [Q(1)]
    for j in range(len(z)-1):
        denominators.append(denominators[-1]*(Q(n,2)+j))
    return [P([g[i]/v for i,v in enumerate(denominators)]) for g in (p,h)]


def positive_unit(q,depth=0):
    """Signed Bernstein coefficients, split at the midpoint if necessary."""
    assert depth < 60
    assert q[0]>0
    signed = A(q.coeffs()[::-1])(A([1,1])).coeffs()
    if all(v>0 for v in signed):
        return 1
    half = arb(1)/2
    return positive_unit(q(A([0,half])),depth+1)+positive_unit(q(A([half,half])),depth+1)


def positive_ray(p,start,cuts):
    assert p(start)>0 and p.leading_coefficient()>0
    q = A(p)
    end = max(Q(16*p.degree()+1000),start+1000,1+max(cuts,default=Q(0)))
    assert all(v>0 for v in q(A([arb(end),1])))
    pieces = 0
    for right in cuts+[end]:
        assert right>start
        pieces += positive_unit(q(A([arb(start),arb(right-start)])))
        start = right
    return pieces


def exponential(a,b):
    # q(x) encloses exp(a+bx) pointwise on [0,1] by Taylor's theorem.
    c = [arb(a).exp()]
    for i in range(1,121):
        c.append(c[-1]*arb(b)/i)
    err = abs(c[-1]*arb(b)/121)*arb(max(b,Q(0))).exp()
    c[0] += (-err).union(err)
    return A(c)


def power51(source,record,p,s):
    assert source['R']=='19/13' and source['powers']==[6,10,14]
    c = list(map(Q,source['co']))
    blocks = [Matrix([list(map(Q,row)) for row in block]) for block in source['B']]
    assert len(c)==len(blocks)==30 and c[0]==1 and min(c)>0 and Q(source['q'])==sum(c)
    for B in blocks:
        assert B==B.transpose() and B.nrows()==3
        assert B[0,0]>0 and B[0,0]*B[1,1]>B[1,0]**2 and B.det()>0
    W = Q(record['kernel_weight'])
    y = Matrix([list(map(Q,record['origin']))])
    assert W>0 and (y*blocks[0].inv()*y.transpose())[0,0]/W==Q(record['C'])
    powers = [P([1,-1])**i for i in [6,10,14]]
    rhs = P([])
    for i in range(3):
        rhs -= powers[i]*(2*y[0,i]/sum(c))
        for j in range(3):
            factor = sum(h*B[i,j] for h,B in zip(c,blocks))
            rhs -= powers[i]*powers[j]*(W*factor/sum(c)**2)
    full = Q(19,13)
    d = (full-1)*s
    q = A(rhs)*exponential(s/2,d/2)-A(p)(A([arb(s),arb(d)]))
    return full,positive_unit(q)


def compact(n,rec,source,P,s,C,t,charges):
    X,F,m,split,blocks = shell_data(n,source)
    assert t>0 and all(1<tau<X[-1] and b>0 for tau,b,c in charges)
    B = sum(blocks[0,0])
    pieces = 0
    for i,(l,r) in enumerate(zip(X,X[1:])):
        j = sum(i>=v for v in split)
        linear = 2*C*blocks[0,j][0]*t/B
        quad = C*sum(blocks[j,j])*t*t/B**2
        cuts = [l]+sorted(set(tau for tau,b,c in charges if l<tau<r))+[r]
        for a,b in zip(cuts,cuts[1:]):
            paid = sum((cost/count for tau,count,cost in charges if a<tau),Q(0))
            y = F[i]+(a-l)*m[i]
            w = (b-a)*m[i]
            v = s*a/2
            d = s*(b-a)/2
            q = -A(P)(A([arb(2*v),arb(2*d)]))
            q += exponential(v-y,d-w)*arb(linear)
            q -= exponential(v-2*y,d-2*w)*arb(quad)
            if paid:
                q += exponential(v,d)*arb(paid)
            pieces += positive_unit(q)
    return X[-1],pieces


def check(n,record):
    z = list(map(Q,record['laguerre']))
    assert len(z)>=2
    ctx.prec = max(768,4*len(z))
    p,h = radial(n,z)
    assert min(p(0),h(0))>0
    s,C,t = [Q(record[k]) for k in ('s0','C','amplitude')]
    charges = counts(n,record)
    assert s>0 and C>=0
    if C==0:
        assert not charges
        end,segments = Q(1),0
    elif n==51:
        end,segments = power51(kernel(n,record),record,p,s)
    else:
        end,segments = compact(n,record,kernel(n,record),p,s,C,t,charges)
    tail = positive_ray(-p,s*end,list(map(Q,record.get('physical_cuts',[]))))
    fourier = positive_ray(h,Q(0),list(map(Q,record.get('fourier_cuts',[]))))
    normalized = (p(0)+C+sum(D for _,_,D in charges))/h(0)
    # Half-integer Gamma by recursion from Gamma(1/2)=sqrt(pi).
    denom = arb(1) if n%2==0 else arb.pi().sqrt()
    for i in range(n,0,-2):
        denom *= arb(i)/2
    density = arb(normalized)*(arb(s/8).sqrt()**n)/denom
    bound = record['upper' if n<=48 else 'density_upper']
    assert 0<density<arb(decimal(bound)) and decimal(bound)<decimal(PRIOR[n])
    if n>=49:
        assert decimal(record['previous_upper'])==decimal(PRIOR[n])
    return f"{n}D < {bound} F={fourier} P={tail} compact={segments}"


def dimensions():
    return sorted(int(f.stem[1:]) for dir in ('a09','a18')
                  for f in (SPRINT/dir/'certificates').glob('d*.json'))


if __name__=="__main__":
    for n in list(map(int,sys.argv[1:])) or dimensions():
        start=time.process_time()
        record,digest = witness(n)
        print(check(n,record),digest,round(time.process_time()-start,3),flush=True)
