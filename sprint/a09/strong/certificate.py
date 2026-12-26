"""Reconstruct the BV3 pair polynomial and certify the cyclic average inequality."""
from pathlib import Path
from math import comb, factorial, isfinite
from fractions import Fraction as F
import json
from flint import fmpq as Q, fmpq_poly as P, arb, ctx

HERE=Path(__file__).resolve().parent
X=P([0,1])
def dyad(x):
    return Q(*float(x).as_integer_ratio())

def number(entry):
    return sum(dyad(float.fromhex(x)) for x in entry)

def gegen(n,d):
    a=[P([1]),X*(n-2)]
    for i in range(1,d):
        a.append(((2*i+n-2)*X*a[-1]-(i+n-3)*a[-2])/(i+1))
    return a[:d+1]

def polynomial(w,return_diagonal=False):
    diagonal=P([0])
    n,d=w['dim'],w['d_bv']
    b=w['b']
    obj=1+number(b['b00'])
    p=P([1+2*number(b['b01'])+number(b['b11'])])
    for a,g in zip(w['a'],gegen(n,2*d)[1:]):
        p+=number(a)*g/g(1)
        obj+=number(a)
    for k,block in enumerate(w['G']):
        b=block['entries']
        G=gegen(n+2*k,d-k)
        for i,row in enumerate(b):
            q=sum(number(x)*z for x,z in zip(row,G))
            diagonal+=(1-X*X)**k*q*G[i]
            if k==0:
                p+=2*q(1)*G[i]
                obj+=G[i](1)*q(1)
    p+=diagonal
    return (p,obj,diagonal) if return_diagonal else (p,obj)

def positive(p,l,h):
    """Integer Bernstein coefficients with exact midpoint subdivision."""
    assert l<h and p(l)>0 and p(h)>0
    q=p(X*(h-l)+l)
    d=q.degree()
    # Multiply all Bernstein ordinates by the same positive d! denominator.
    num=q.numer()
    assert q.denom()>0
    z=[int(num[i])*factorial(i)*factorial(d-i) for i in range(d+1)]
    first=[sum(comb(i,j)*z[j] for j in range(i+1)) for i in range(d+1)]
    def prove(row,depth):
        assert depth<=50 and row[0]>0 and row[-1]>0
        if min(row)>0: return 1
        left,right=[row[0]<<d],[row[-1]<<d]
        for j in range(1,d+1):
            row=[u+v for u,v in zip(row,row[1:])]
            left.append(row[0]<<(d-j))
            right.append(row[-1]<<(d-j))
        return prove(left,depth+1)+prove(right[::-1],depth+1)
    return prove(first,0)

def approx(q):
    return float(F(int(q.p),int(q.q)))

def check_pair(w):
    return cyclic(w['dim'],float.fromhex(w['s0_hex']),*polynomial(w))

def cyclic(n,cosine,p,obj):
    c=dyad(cosine)
    T=1/(2*(1-c))
    assert 1<T<=Q(11,10)
    boxes=positive(-p,Q(-1),Q(1,2))
    dp=p.derivative()
    boxes+=positive(dp,1-T/2,c)
    boxes+=positive(dp.derivative()-4*dp,1-T/2,c)
    ctx.prec=256
    def val(t):
        return sum(arb(a)*t**i for i,a in enumerate(p.coeffs()))
    r=arb(T).sqrt()
    assert val(1-T/2)+2*val(r/2)<0
    assert val(c)+2*val(1/(2*r))<0
    print('cyclic pairs PASS',n,'cap',cosine,'endpoint',approx(obj),'boxes',boxes,flush=True)
    return T,obj

def schema(w):
    # Re-serialization with the same canonical dyadics and rectangular arrays
    # makes the C and Python reconstructions unambiguous.
    assert set(w)=={'format','dim','d_bv','s0_hex','b','a','G'}
    assert w['format']=='bv3_exact_certificate_v1'
    n,d=w['dim'],w['d_bv']
    assert type(n) is int and 9<=n<=48 and type(d) is int and 1<=d<=30
    def hx(x):
        y=float.fromhex(x)
        assert isfinite(y) and y.hex()==x
    def entry(e):
        assert type(e) is list and len(e)==2
        for x in e: hx(x)
    hx(w['s0_hex'])
    assert set(w['b'])=={'b00','b01','b11'}
    for e in w['b'].values(): entry(e)
    assert type(w['a']) is list and len(w['a'])==2*d
    for e in w['a']: entry(e)
    assert type(w['G']) is list and len(w['G'])==d+1
    for k,g in enumerate(w['G']):
        m=d+1-k
        assert set(g)=={'k','order','entries'}
        assert type(g['k']) is int and type(g['order']) is int
        assert g['k']==k and g['order']==m
        rows=g['entries']
        assert type(rows) is list and len(rows)==m
        for row in rows:
            assert type(row) is list and len(row)==m
            for e in row: entry(e)
        assert all(rows[i][j]==rows[j][i] for i in range(m) for j in range(i))

def triple_input(w):
    schema(w)
    # The C checker also tests an unrelated pair inequality. Only its PSD and
    # 3D statements are used. b00 and b01 are absent from both the G blocks
    # and the 3D polynomial. Independently validate the original B block.
    b=w['b']
    a,d,e=[number(b[k]) for k in ('b00','b01','b11')]
    assert a>=0 and e>=0 and a*e>=d*d
    f=dict(b,b00=[float(2**62).hex(),float(0).hex()],b01=[float(-128 if e>dyad(4e-15) else -2).hex(),float(0).hex()])
    return json.dumps(dict(w,b=f),separators=(',',':'))+'\n'


def harmonic_sum(n,coeffs):
    return sum(number(a)*g/g(1) for a,g in zip(coeffs,gegen(n,len(coeffs))[1:]))

def canonical(x):
    y=float.fromhex(x)
    assert isfinite(y) and y.hex()==x
    return y

def family(w):
    # Remove the independent scalar harmonic part. The remaining terms
    # scale linearly with (G,B), including their contribution to N.
    p,N=polynomial(w)
    return p-1-harmonic_sum(w['dim'],w['a']),N-1-sum(map(number,w['a']))

def family_polynomial(w,parts,shell):
    keys={'base','s0_hex','scale','a'}
    assert set(shell)==keys or set(shell)==keys|{'inner','q'}
    c=canonical(shell['s0_hex'])
    assert .5<c<=canonical(w['s0_hex'])
    scale=dyad(canonical(shell['scale']))
    assert scale>0
    a=shell['a']
    assert type(a) is list and len(a)==len(w['a'])
    for pair in a:
        assert type(pair) is list and len(pair)==2
        for x in pair: canonical(x)
        assert number(pair)>=0
    p,N=parts
    return c,1+scale*p+harmonic_sum(w['dim'],a),1+scale*N+sum(map(number,a))

def from_family(w,parts,shell):
    return cyclic(w['dim'],*family_polynomial(w,parts,shell))

def coupled_pair(n,p,t,l,coeff):
    assert 1<l<t<=Q(11,10)
    assert len(coeff)>1 and min(coeff)>=0
    q=sum(a*g/g(1) for a,g in zip(coeff,gegen(n,len(coeff)-1)))
    assert q(1)==sum(coeff)
    f=p+q
    boxes=positive(-f,Q(-1),1-t/(2*l))
    df=f.derivative()
    boxes+=positive(df,1-t/2,1-1/(2*t))
    boxes+=positive(df.derivative()-4*df,1-t/2,1-1/(2*t))
    ctx.prec=256
    def val(h,a,b,c):
        x=arb(a+b-c)/(2*arb(a*b).sqrt())
        v=arb(0)
        for u in reversed(h.coeffs()):
            v=v*x+arb(u)
        return v
    for a,b in [(1,1),(1,l),(l,l)]:
        for c in (1,l):
            assert val(f,a,b,c)+val(f,a,c,b)+val(f,b,c,a)<0
        for c in (l,t):
            assert val(f,a,b,c)+val(p,a,c,b)+val(p,b,c,a)<0
    return boxes

def adjustment(count,b,coeff):
    a=(2*b*coeff[0]-sum(coeff))/count
    m=count-b*(b*coeff[0]-sum(coeff))/count
    assert a>=0 and m>0
    return Q((m*10**6).ceil(),10**6),a

def coupled_weights(costs,shells,constraints,alpha):
    assert len(costs)==len(shells)==len(constraints)==len(alpha)
    u=[Q(s)/M for s,(_,M) in zip(costs,constraints)]
    for k in reversed(range(len(u))):
        assert u[k]>=0,(k,approx(u[k]))
        if 'inner' in shells[k]:
            u[shells[k]['inner']]-=alpha[k]*u[k]
    print('nonnegative shell weights PASS',len(u),'entries',flush=True)
