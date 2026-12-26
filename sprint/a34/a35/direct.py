"""Spot-check the three-row certificates with full graph actions in Arb.

The numerical proposal is shared. The mathematical checks here do not use
the verifier's edge formula, floor approximation, commutator implementation,
or incomplete gamma sums. This script samples rather than replaying a table.
"""
import json
from pathlib import Path
from math import comb, prod
from functools import lru_cache
import sys
from flint import arb as A, ctx

if not __debug__:
    raise RuntimeError("Enable assertions")
sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parents[2] / "a35"
sys.path.insert(0,str(HERE))
import blocks, radial, radial_blocks, propose_radial, check


def graph(n,k,m):
    minor = [6-n, n+2*k-4, 2-n-2*k, n+2*m-6, 4-n-2*m]

    def residue(u,axis,direction):
        # Cramer formula in ../casimir.md, all eigenvalues doubled.
        r = [n+2*(t-i) for i,t in enumerate(u,1)]
        z = direction*r[axis]
        return prod(z-x for x in minor), prod(z-x for x in r+[-a for a in r] if x != z)

    @lru_cache(120000)
    def weight(u,t,axis):
        a,b = residue(u,axis,1)
        c,d = residue(t,axis,-1)
        assert a*b>0 and c*d>0
        return (A(a*c)/(b*d)).sqrt()

    @lru_cache(100000)
    def casimir(u):
        return sum(a*(a+n-2*i) for i,a in enumerate(u,1))

    def apply(v):
        J,D = {},{}
        for u,w in v.items():
            for axis in range(3):
                for sign in (-1,1):
                    t = list(u)
                    t[axis] += sign
                    i,j,h = t
                    if not i>=k>=j>=m>=h>=0: continue
                    t = tuple(t)
                    y = w*weight(min(u,t),max(u,t),axis)
                    J[t] = J.get(t,0)+y
                    D[t] = D.get(t,0)+(casimir(u)-casimir(t))*y/2
        return J,D
    return apply


@lru_cache(1024)
def harmonic(m,x):
    return comb(x+m-3,x)*(2*x+m-2)//(m-2)


def dimension(n,weight):
    num = den = 1
    for i,x in enumerate(weight,1):
        m = n+2-2*i
        num *= harmonic(m,x)
        for j,y in enumerate(weight[i:],i+1):
            # Correction in shifted Weyl coordinates
            num *= (2*x+n-2*i)**2-(2*y+n-2*j)**2
            den *= (2*x+n-2*i)**2-(n-2*j)**2
    assert num%den == 0
    return num//den


def dot(x,y):
    return sum(a*y.get(t,0) for t,a in x.items())


def norm(x):
    return A(dot(x,x)).sqrt()


def cost(n,k,m,v):
    a=sum(x*A(dimension(n,u)).sqrt() for u,x in v.items())
    return a*a/dimension(n-1,(k,m))/dot(v,v)


def diff(x,y,c=1):
    return {i:x.get(i,0)-c*y.get(i,0) for i in x.keys()|y.keys()}


def direct(n,k,m,s,v,w,b,a):
    act=graph(n,k,m)
    jv,dv=act(v)
    jb,db=act(b)
    jw,_=act(w)
    assert all(jv.get(i,0)>=s*u for i,u in v.items())
    P=cost(n,k,m,v)
    ray=dot(v,jv)/dot(v,v)
    assert ray>s
    base=(1-s)*P/(ray-s)*((1-s)/2)**(A(n)/2)
    g=diff(dv,jv)
    e=diff(g,diff(jb,b,s))
    _,de=act(e)
    c=(1-s)/(n-1)
    rem=diff(jw,w,s)
    pairing=dot(v,w)-dot(jv,jw)
    Y=(pairing**2/(dot(rem,rem)/c**2+a*a*dot(w,w))-4*c*c*dot(g,g))*a/10
    assert Y>0
    denominator=(1-(s+4*c)**2)*Y
    return base,(c**3*norm(e)*norm(de)/denominator).sqrt(),(c**5*norm(b)*norm(db)/denominator).sqrt()


def pair(n,s,L0,L1,D,T):
    # Independent integration of the sign majorant.
    N=n-1
    c=(1-s)/N
    p=L1/2
    l=L0+c*(2*s+4*c)*(1+4*L0+8*L1)/(1-(s+4*c)**2)
    Q=(A(T)/N).cosh()/(2*(1-s)*N)
    K=(1+4*l+16*p)*(1+12*l+80*p)
    E=(A(T+1)/N).exp()
    z=A(T*n)/N
    ratio=2*(-D*n/(2*N)).exp()/(1-(1+z)*(-z).exp())**2

    def sign(v):
        def moment(r,cut):
            return sum(comb(r,j)*v**(r-j)*(-1)**j*cut.gamma_lower(j+4) for j in range(r+1))/6
        def absolute(r):
            if r%2==0:return moment(r,A(T))
            return (2*moment(r,v) if v>0 else 0)-moment(r,A(T))
        return (moment(1,A(T))+(2*l+2*E/(5*N))*absolute(2)+(l*l+2*p)*absolute(3)
                +2*l*p*absolute(4)+p*p*absolute(5)+K*Q*A(T).gamma_lower(6)/30)

    return sign(A(-1)).max(sign(D)),ratio


def trial(row):
    return propose_radial.propose(row["args"],row["a"],row["batch"],row["degree"])


def singleton(row):
    n,k,m=row["args"][:3]
    p,v,w,b=trial(row)
    u,_,L=radial.angular(n,k,m,p,v,w,b,row["a"])
    ctx.prec=250
    s=A(p)/10**13
    base,l0,l1=direct(n,k,m,s,v,w,b,row["a"])
    assert base<u and l0<L[0] and l1<L[1]
    sig,ratio=pair(n,s,l0,l1,A(row["D"]),row["T"])
    assert sig<0 and base*ratio<A(row["upper"])
    print("singleton",n,"m",m,"sign",sig.str(9),"density", (base*ratio).str(11),flush=True)


def radial_block(row):
    lo,hi=row['lo'],row['hi']
    n,k,m=row['args'][:3]
    uParams,vals=radial_blocks.prepare(lo,hi,row["args"],row["a"],row["batch"],row["degree"])
    out=dict(radial_blocks.bounds(row,verify=False))
    assert all(radial_blocks.decode(z).contains(x) for x,z in zip(vals,row["proof"]))
    _,v,w,b=trial(row)
    ctx.prec=250
    t=A(n-lo)/(hi-lo)
    s=(1-vals[6])*((1-t)*vals[4]+t*vals[5])
    base,l0,l1=direct(n,k,m,s,v,w,b,row["a"])
    assert l0<uParams[2][0].upper() and l1<uParams[2][1].upper()
    sig,ratio=pair(n,s,l0,l1,A(row["D"]),row["T"])
    assert sig<0 and base*ratio<A(out[n])
    print("radial block",lo,hi,"interior",n,"m",m,"sign",sig.str(9),"density", (base*ratio).str(11),flush=True)


def log_block(row):
    lo,hi=row['lo'],row['hi']
    n,k,m=row['args'][:3]
    out=dict(blocks.bounds(row,verify=True))
    v=check.propose(row["args"])
    ctx.prec=250
    P=cost(n,k,m,v)
    jv,_=graph(n,k,m)(v)
    lam=dot(v,jv)/dot(v,v)
    s=lam-(1-lam)*2/n
    result=P*(n+2)/A('3.77')*((1-s)/2)**(A(n)/2)
    assert result<out[n]
    print("log block",lo,hi,"interior",n,"m",m,"density",result.str(11),flush=True)


if __name__=="__main__":
    ctx.prec=200
    print("gain lower estimate",A(2001)/2002+A.pi().sqrt()/2*2000/2001*(A(2002)/2003).sqrt()-1001*A("0.95")**1000)
    records=json.loads((HERE/"radial.json").read_text())
    for i in (0,9):
        singleton(records[i])
    rows=[json.loads(line) for line in (HERE/"radial_blocks.jsonl").read_text().splitlines()]
    for m in (0,1):
        radial_block(next(row for row in rows if row['args'][2]==m))
    log_block(json.loads((HERE/"blocks.jsonl").read_text().splitlines()[0]))
