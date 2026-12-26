"""Inter-level angular recurrences."""
from kernels import reduce_rows,poly,A,gegen,comb

def lower(n,i,k,s,pair,M):
    A0=1-s*s
    rows=[list(pair)]
    x1,y1=A(0),A(0)
    for r in range(k,0,-1):
        N=n+2*r
        C=(i-r)*(i+r+n-2)
        l=(k-r)*(k+r+n-3)
        x,y=rows[-1]
        rows.append([(l*x1+(N-4)*(s*x-A0*y))/(l+N-4),
                     (l*y1+(N-4)*((1+C)*x-(N-4)*s*y-2*l*(x-s*x1)/A0))/(l+N-4)])
        x1,y1=x,y
    rows.reverse()
    for j in range(1,M):
        p=rows[0]
        l=k*(k+n-3)
        if k:
            q=rows[1]
            # A * B = 2 l (p-t q); A=(1-t^2), B=A p''-(n-1)t p'+Cp
            if j==1: B0=B1=A(0)
            B= (2*l*(p[j-1]-s*q[j-1]-(q[j-2] if j>1 else 0))+2*s*B1+B0)/A0
            B0,B1=B1,B
        else: B=A(0)
        p.append((B+(2*j+n-3)*j*s*p[j]-(i-j+1)*(i+j+n-3)*p[j-1])/(A0*j*(j+1)))
        for r in range(1,k+1):
            N=n+2*r
            p=rows[r]
            l=(k-r)*(k+r+n-3)
            z=(l*rows[r+1][j] if l else A(0))-(l+N-4)*rows[r-1][j]
            p.append(((2*j+1)*s*p[j]+j*p[j-1]+z/(N-4))/(A0*(j+1)))
    return rows

def fast_sum(n,k,s,coeff,M):
    a=reduce_rows(n,k,s,coeff)
    lo,hi=min(a),max(a)
    out=[poly([]) for _ in range(k+1)]
    for i,pair in enumerate(gegen(n+2*k,hi-k,s),k):
        if i in a:
            for r,p in enumerate(lower(n,i,k,s,pair,M)):
                out[r]+=a[i]*poly(p)
    g=poly([])
    for r,b in enumerate(out):
        d=comb(n+r-3,r)-(comb(n+r-5,r-2) if r>=2 else 0)
        g+=b*b*A(d)
    return poly([g[j] for j in range(M+1)])

if __name__=='__main__':
    from kernels import diag,ctx
    ctx.prec=300
    for n in (10,120,490):
        for i,k in ((5,2),(15,5),(21,12)):
            M=20
            s=A('0.5654')
            x=lower(n,i,k,s,list(gegen(n+2*k,i-k,s))[-1],M)
            for r,p in enumerate(x):
                y=diag(n,i,k,r,s,list(gegen(n+2*r,i-r,s))[-1],M)
                for j,u in enumerate(p):
                    assert u.overlaps(y[j]), (n,i,k,r,j,u,y[j])
    print("ok")
