"""Seven-dimensional angular charge with a conditional long-vertex transfer."""
from flint import fmpq as Q,arb
from transfers import bounds,next_radius as upper,S0,B0,C0,A0,integral,slope
from certify import density
from functools import lru_cache

H=Q(1873,1000)
J=Q(196,100)
P=700
mu=265
K=Q(185,100)
e=Q(11,10000)
k=Q(309,1000)
alpha,eta=15100,28900

def cap(y):
    Z=(y-B0)/(4-y-B0)
    z0=((K-1)*k+e)/K
    return K*max(0,1-z0/Z)

def cost(y):
    r=Q(582,100)*(1-y/2)
    c=cap(y)
    assert c*r<1-7*e
    return (-(1-7*e-c*r)*49/y+7*c*(1-r)/(2-y))/16


def short(x,y,depth=0):
    F,_,_=bounds(x,y)
    if F>=P+mu*cost(y):return 1
    assert depth<22,('short',float(x),float(y),float(F),float(P+mu*cost(y)))
    m=(x+y)/2
    return short(x,m,depth+1)+short(m,y,depth+1)

@lru_cache(maxsize=16384)
def ext(s,b,c,q):
    # Round down for efficient evaluation.
    grid=10**8
    s=max(S0,Q(int(s*grid),grid));b=max(B0,Q(int(b*grid),grid))
    c=max(C0,Q(int(c*grid),grid))
    return Q(int(integral(s,b,c,q,10)*10**9),1000)

def long(x,y,transition,depth=0):
    # x=J treats q>=J.
    uniform=x==J
    C=slope(7,y)*(x-A0) if not uniform else 0
    z0,z1=(C0,upper(H)) if transition else (upper(H),upper(y))
    def visit(i,j,l,r,h=0):
        j=min(j,upper(r))
        if j<i:return 0
        l=max(l,4/(4-i))
        if uniform:
            s=S0
            correction=0
        else:
            s=S0+slope(5,j)*(i-B0)
            correction=alpha*(C-(r-C0))+eta*(slope(6,r)*(l-C0)-(j-B0))
        v=ext(s,i,l,x)-P+correction
        if v>0:
            if not transition:return 1
            w2=max(l-j,r-upper(r))*(x-r)
            beta=arb((x-r)/(r-i)).sqrt().atan()
            d=(K-1)/(4*K+1)
            beta0=arb((H-4/(4-i))/(4/(4-j)-j)).sqrt().atan()
            beta1=arb((H-l)/max(l-j,r-upper(r))).sqrt().atan()
            discount=((K-1)*2*arb.pi()/5-(K-1-d)*(beta0+beta1)).max(arb(0))/2
            target=mu*max(0,1-7*(i-B0))*(d*(arb.pi()-beta)-discount).max(arb(0))
            if arb(w2).sqrt()*v>=target: return 1
        if h>=28:
            if depth>=13 or uniform:
                raise AssertionError(('long',*(float(t) for t in (x,y,i,j,l,r,v))))
            return None
        if j-i>r-l:
            m=(i+j)/2
            a=visit(i,m,l,r,h+1)
            b=visit(m,j,l,r,h+1) if a is not None else None
        else:
            m=(l+r)/2
            a=visit(i,j,l,m,h+1)
            b=visit(i,j,m,r,h+1) if a is not None else None
        return None if b is None else a+b
    count=visit(B0,upper(z1),z0,z1) if z1<=x else None
    if count is not None:return count
    m=(x+y)/2
    return long(x,m,transition,depth+1)+long(m,y,transition,depth+1)

def verify():
    gamma=Q(22,70)*(K-1)/K
    assert 0<gamma<1 and gamma**3<3*e*(1-gamma**2)
    assert 0<7*e<1 and (1+4*k)**2<5 and K>1
    assert A0<H<J<2 and 0<P<10**6 and mu>0 and min(alpha,eta)>0
    z0=((K-1)*k+e)/K
    q1=Q(183,100)
    assert 0<z0<Q(1,7) and K*(1-z0)>1
    assert cap(q1)>1 and cap(q1)>Q(112,9)*(q1-A0)
    assert 7*(q1-B0)<K*(1-z0)
    assert (Q(582,100)-3)**2<8 and Q(582,100)*(1-A0/2)<1
    print('short',short(A0,H),flush=True)
    assert ext(S0,B0,C0,J)>P
    print('tail',long(J,J,True),flush=True)
    print('other',long(H,J,False),flush=True)
    print('transitions',long(H,J,True),flush=True)
    d=density(Q(P,10**6))
    print('7D PASS',ext.cache_info(),'fraction',Q(P,10**6),'endpoint',d,float(d))
    return d

if __name__=='__main__':
    assert __debug__
    assert verify()<Q(316242565048599,10**15)
