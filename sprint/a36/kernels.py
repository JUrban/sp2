"""Taylor coefficients of two-row representation kernels."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'lead'/'paths'))
from verify import transitions, dimensions, solve, A, ctx, comb
from flint import arb_poly as poly
if not __debug__: raise RuntimeError("Enable assertions")

def setup(n,k,s,ranges):
    assert n>=6 and k>=0 and 0<s<1
    nodes = sorted((i,j) for j,a,b in ranges for i in range(a,b+1))
    loc = {v:index for index,v in enumerate(nodes)}
    assert len(nodes)>0 and len(nodes)==len(loc)
    D = list(dimensions(n,nodes))
    rows = []
    for r,(i,j) in enumerate(nodes):
        assert i>=k>=j>=0
        row = {r:-s}
        for v,a,b in transitions(n,k,i,j):
            if v in loc:
                assert a>0 and b>0
                row[loc[v]] = A(a)/b
        rows.append(row)
    weights = solve(rows)
    rank = comb(k+n-2,k) - (comb(k+n-4,k-2) if k>=2 else 0)
    cost = sum(w*d for w,d in zip(weights,D))
    mass = rank**2*sum(w*w*d for w,d in zip(weights,D))
    assert rank>0 and cost>0 and mass>0
    return dict(zip(nodes,[w*d for w,d in zip(weights,D)])),rank,cost,mass

def reduce_rows(n,k,s,coeff):
    # t P_{i,j-1} = sum_u T_{(i,j-1),u} P_u for full graph.
    x=poly([s,1])
    out={u:poly([a]) for u,a in coeff.items()}
    for j in range(max(j for _,j in coeff),0,-1):
        for i in [i for i,h in out if h==j]:
            p=out.pop((i,j))
            tr=list(transitions(n,k,i,j-1))
            (u,a,b)=tr[2]
            assert u==(i,j) and a>0
            p*=A(b)/a
            out[i,j-1]=out.get((i,j-1),poly([]))+x*p
            for u,a,b in tr:
                if a and u!=(i,j): out[u]=out.get(u,poly([]))-p*(A(a)/b)
    return {i:p for (i,j),p in out.items()}

def gegen(n,L,s):
    prev,cur=A(0),A(1)
    for i in range(L+1):
        yield (cur,i*(prev-s*cur)/(1-s*s))
        prev,cur=cur,((2*i+n-2)*s*cur-i*prev)/(i+n-2)

def diag(n,i,k,r,s,pair,M):
    """Eigenspace indexed by r of the one-row matrix polynomial."""
    N=n+2*r
    I=i-r
    K=k-r
    B=1-s*s
    L=M+2*K
    p=list(pair)
    for j in range(L-1):
        p.append(((2*j+N-1)*(j+1)*s*p[-1]-(I-j)*(I+j+N-2)*p[-2])/(B*(j+1)*(j+2)))
    prev=[A(0)]*(L+1)
    S=prev
    z0=A(0)
    for h in range(K):
        z=A((I-h)*(I+h+N-2)*(h+1)*(h+N-3))/((2*h+N-3)*(2*h+N-1))
        Snew=[u-v for u,v in zip(p,S)]
        q=[u-v for u,v in zip(S,Snew)]
        S=Snew
        L-=2
        prev,p=p,[(z0*prev[j]+B*(j+2)*(j+1)*q[j+2]-s*(j+1)*(2*j+1)*q[j+1]-j*j*q[j])/z for j in range(L+1)]
        z0=z
    return poly(p)

def sumsq(n,k,s,coeff,M,debug=False):
    a=reduce_rows(n,k,s,coeff)
    lo,hi=min(a),max(a)
    out=poly([])
    for r in range(k+1):
        b=poly([])
        for i,pair in enumerate(gegen(n+2*r,hi-r,s),r):
            if i in a:
                b+=a[i]*diag(n,i,k,r,s,pair,M)
        d=comb(n+r-3,r)-(comb(n+r-5,r-2) if r>=2 else 0)
        if debug: print(r,float((b[0]*b[0]*d).log()),b[0].rel_accuracy_bits(),flush=True)
        out+=b*b*A(d)
    return poly([out[j] for j in range(M+1)])

if __name__=='__main__':
    from sweep import candidate
    from time import perf_counter
    n,k,L,M,prec=map(int,sys.argv[1:])
    ctx.prec=prec
    _,(_,_,s,ranges)=candidate(n,k,L)
    print(n,k,s,ranges,flush=True)
    s=A(str(s))
    start=perf_counter()
    coeff,rank,cost,mass=setup(n,k,s,ranges)
    print('setup',perf_counter()-start)
    p=sumsq(n,k,s,coeff,M,True)
    h=(1-s*s)**(A(n-3)/2)*(A(n)/2).gamma()/((A(n-1)/2).gamma()*A.pi().sqrt())/mass
    print('setup+jet',perf_counter()-start)
    print('density',p[0]*h)
    print('log-slope',p[1]/p[0]-(n-3)*s/(1-s*s))
    print('log-curve',2*p[2]/p[0]-(p[1]/p[0])**2-(n-3)*(1+s*s)/(1-s*s)**2)
