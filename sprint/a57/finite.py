"""Small-dimensional bridge for the cube-root estimate."""
from math import comb,isqrt,log1p,sqrt,cos,pi
from flint import arb as R, ctx
if not __debug__:
    raise RuntimeError("Enable assertions")
ctx.prec=128

def profile(t):
    if not 0<t<1:return 0
    return t*(1-t)**5*(1+5*t+1.5*t**2)

def trial(n):
    a,b,c=.1875,.02078,.00154
    m=n-5
    k=round(b*m-1)
    q=log1p(1/a)
    l=log1p(1/c)
    center=c*m-.5
    W=max(2.5,sqrt(n*c)*2)
    L=7*(1.645*n)**(1/3)
    tau=.2227*L
    v={}
    for j in range(max(0,round(center-W)),min(k,round(center+W))+1):
        p=cos(pi*(j-center)/(2*W))
        high=a*m-1.5+(tau-l*(j-center))/q
        for i in range(max(k,round(high-L/q)),round(high)+1):
            t=q*(high-i)/L
            v[i,j]=max(0,round(p*profile(t)*1e10))
    return k,{u:t for u,t in v.items() if t}

def harmonic(n,i):
    return comb(n+i-3,i)*(2*i+n-2)//(n-2)
def series(n,rows):
    a,b=min(rows),max(rows)
    h={a:harmonic(n,a)}
    for i in range(a,b):
        h[i+1]=h[i]*(n+i-2)*(n+2*i)//((i+1)*(n+2*i-2))
    return h
def score(n,k,v):
    assert type(n)==type(k)==int and n>=6 and v
    assert all(type(i)==type(j)==type(t)==int and i>=k>=j>=0 and t>0 for (i,j),t in v.items())
    X=series(n,[i for i,j in v])
    Y=series(n-2,[j for i,j in v])
    cost=R(0)
    N=Q=0
    for (i,j),t in v.items():
        D=X[i]*Y[j]*((i-j+1)*(i+j+n-3))//((i+1)*(i+n-3))
        cost+=t*R(D).sqrt()
        N+=t*t
        for r,w in enumerate([(i+1,j),(i,j+1)]):
            if w not in v:continue
            x,y=2*i+n-2,2*j+n-4
            if r:x,y=y,x
            rho=n-4
            b=2*k+n-3
            num=(x+rho)*(x+2-rho)*((x+1)**2-b*b)**2
            den=4*x*(x+2)*(x*x-y*y)*((x+2)**2-y*y)
            assert num>0 and den>0
            Q+=2*t*v[w]*isqrt((num<<128)//den)
    q=R(Q)/(N<<64)
    assert 0<q<1
    P=cost**2/(N*harmonic(n-1,k))
    if n>=1000:
        assert all(3*(i+j+1)<=n-4 for i,j in v)
        b=1+(R(n+2)/R('3.76')).log()+P.log()+R(n)/2*((1-q)/2).log()
    else:
        s=q-2*(1-q)/n
        assert 0<s<1
        b=((n+2)*P/2).log()+R(n)/2*((1-s)/2).log()- (1-(2*s-1).max(R(0))**n).log()
    return (b+n*((2*R.pi()).log()-1)/2)/R(n).root(3)
if __name__=="__main__":
    small=[]
    for n in range(1,128):
        b=R(0).min(R(2*n).log()-n*R(2).log()/2)
        small.append(((b+n*((2*R.pi()).log()-1)/2)/R(n).root(3),n))
    print("trivial and Rankin",max(small))
    assert max(small)[0]<R('2.98')
    finite=[]
    for n in range(128,5000):
        s=score(n,*trial(n))
        assert s<R('2.81'),(n,s)
        finite.append((s.upper(),n))
    print("graph",max(finite))
