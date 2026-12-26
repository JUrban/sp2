"""Small graph trial proposals. The verification uses integer weights."""
from enclose import R,ctx,goal
from finite import trial,score,series
from math import sqrt,log,exp
ctx.prec=220

def relax(n,k,v,steps=16):
    labels=list(v)
    index={t:j for j,t in enumerate(labels)}
    X=series(n,[i for i,j in labels])
    Y=series(n-2,[j for i,j in labels])
    cost=[]; edges=[]
    for r,(i,j) in enumerate(labels):
        D=X[i]*Y[j]*((i-j+1)*(i+j+n-3))//((i+1)*(i+n-3))
        cost.append(.5*log(D))
        for d,w in enumerate([(i+1,j),(i,j+1)]):
            if w not in index:continue
            x,y=2*i+n-2,2*j+n-4
            if d:x,y=y,x
            rho=n-4
            b=2*k+n-3
            num=(x+rho)*(x+2-rho)*((x+1)**2-b*b)**2
            den=4*x*(x+2)*(x*x-y*y)*((x+2)**2-y*y)
            edges.append((r,index[w],sqrt(num/den)))
    M=max(cost)
    c=[exp(x-M) for x in cost]
    u=[float(v[k]) for k in labels]
    for _ in range(steps):
        g=[0.]*len(u)
        for i,j,w in edges:
            g[i]+=w*u[j];g[j]+=w*u[i]
        N=sum(t*t for t in u)
        q=sum(a*b for a,b in zip(g,u))/N
        B=sum(a*b for a,b in zip(c,u))
        s=q-2*(1-q)/n
        t=(q-s)*N/B
        u=[max(0.,x+.85*(y-s*x-t*z)/q) for x,y,z in zip(u,g,c)]
    v={k:round(x) for k,x in zip(labels,u) if round(x)>0}
    return k,v

def bound(n):
    b=R(0).min((R(n+2)/2).log()-n*R(2).log()/2)
    return (b+n*goal)/R(n).root(3)

def improve(n):
    r=bound(n)
    if n>=90:
        v=trial(n)
        r=r.min(score(n,*v))
        if r+R(n).log()/R(n).root(3)/3>R("2.89"):
            r=r.min(score(n,*relax(n,*v)))
    return r
