"""Full graph polynomial expansion and conversion to spherical coefficients."""
from kernels import reduce_rows,poly,A,ctx,setup,comb

def harmonic(n,L):
    x=poly([0,1])
    prev,cur=poly([]),poly([1])
    for i in range(L+1):
        yield cur
        prev,cur=cur,((2*i+n-2)*cur.left_shift(1)-i*prev)*(A(1)/(i+n-2))

def full(n,k,coeff,modes=None):
    a=reduce_rows(n,k,A(0),coeff)
    lo,hi=min(a),max(a)
    M=max(p.degree() for p in a.values())
    sums=[poly([]) for _ in range(M+1)]
    for i,q in enumerate(harmonic(n+2*k,hi-k),k):
        if i in a:
            for h,c in enumerate(a[i].coeffs()):
                sums[h]+=q*c
    prev=[poly([]) for _ in range(M+1)]
    g=poly([])
    x=poly([0,1])
    h2=poly([-1,0,1])
    for r in range(k,-1,-1):
        N=n+2*r
        l=(k-r)*(k+r+n-3)
        w=poly([])
        for p in reversed(sums): w=w.left_shift(1)+p
        d=comb(n+r-3,r)-(comb(n+r-5,r-2) if r>=2 else 0)
        if modes is None: g+=w*w*A(d)
        if modes is not None: modes.append((r,d,w))
        if r:
            prev,sums=sums,[(l*q+(N-4)*(p.left_shift(1)+p.derivative().left_shift(2)-p.derivative()))*(A(1)/(l+N-4)) for p,q in zip(sums,prev)]
    return g

def expand(n,F):
    # Rodrigues' identity: [F]_l=sum_j F_{l+2j} (l+2j)! / (2^{l+2j} j! (n/2)_{l+j})
    L=F.degree()
    fact,term=A(1),A(1)
    c=[]; b=[]
    for i in range(L+1):
        c.append(F[i]*fact)
        b.append(term)
        fact*=(A(i+1)/2)
        term*=A(2)/((n+2*i)*(i+1))
    out=[]
    B=poly(b)
    for i in range(L+1):
        out.append(sum(a*z for a,z in zip(c[i::2],B.truncate((L-i)//2+1).coeffs())))
        B=B.derivative()
    return out

def prepare(n,k,s,ranges,prec=None,profile=False):
    from time import perf_counter
    L=max(b+j for j,a,b in ranges)
    ctx.prec=prec or (128+2*L)
    s=A(str(s))
    start=perf_counter()
    coeff,rank,cost,mass=setup(n,k,s,ranges)
    if profile: print('setup',perf_counter()-start,flush=True)
    p=full(n,k,coeff)
    if profile: print('full',perf_counter()-start,p.degree(),p(s).rel_accuracy_bits(),flush=True)
    F=expand(n,p*poly([-s,1]))
    if profile: print('expand',perf_counter()-start,min(x.rel_accuracy_bits() for x in F),flush=True)
    assert F[0].overlaps(rank**2*cost)
    assert p(1).overlaps(rank*cost**2)
    assert all(x>0 for x in F)
    return F,p,s,cost,rank,mass

if __name__=='__main__':
    from sweep import candidate
    import sys
    for target in sys.argv[1:]:
        n,k,L=map(int,target.split(','))
        _,x=candidate(n,k,L,12,3.54,round(25+.01*n))
        print(x,flush=True)
        prepare(*x,profile=True)
