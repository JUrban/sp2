"""Reciprocal omission probabilities for both short and long corners."""
from flint import fmpq as Q,arb
from math import isqrt
from transfers import next_radius as upper,S0,B0,C0,A0,integral,slope
from functools import lru_cache

H=Q(1878,1000)
J=Q(198,100)
P=915
mu=416
K=Q(185,100)
e=Q(11,10000)
k=Q(309,1000)
alpha,eta=16270,42000

def density(p):
    u=Q(316373955,10**9)
    f0=Q(2805474856,10**13)
    d=Q(316173759,10**9)
    tau=Q(292020,10**8)
    pi=arb.pi()
    term=(u*105/(16*pi**3))**4*(4*pi/7)**7*Q(16803837047543,200000000000000)**2
    assert term<tau**2
    h=1-d/u
    assert 0<h<1 and (1-h)*(1-f0-h*tau)>1-p
    return d

def cap(y):
    Z=(y-B0)/(4-y-B0)
    z0=((K-1)*k+e)/K
    return K*max(0,1-z0/Z)

def cost(y):
    r=Q(582,100)*(1-y/2)
    c=cap(y)
    assert c*r<1-7*e
    return (-(1-7*e-c*r)*49/y+7*c*(1-r)/(2-y))/16

def root(v):
    assert v>=0
    return Q(isqrt(int(v*10**18))+1,10**9)

def price(n,x,y,r):
    # Upper bound on (1+sqrt(q/(q-c)))/(n+1)-1 for x<=q<=y and c<=r.
    a=2/(2-y)
    if x>r:a=min(a,1+root(x/(x-r)))
    return a/(n+1)-1

@lru_cache(maxsize=16384)
def ext(s,b,c,q,d=10):
    grid=10**8
    s=max(S0,Q(int(s*grid),grid));b=max(B0,Q(int(b*grid),grid))
    c=max(C0,Q(int(c*grid),grid))
    return Q(int(integral(s,b,c,q,d)*10**9),1000)

def short(x,y,depth=0):
    goal=P+mu*cost(y)
    base=ext(S0,B0,C0,x,14)
    if base>=goal:return 1,1
    w0=price(7,x,y,C0)
    def visit(l,r,h=0):
        b=slope(6,r)*(l-C0)
        s=slope(5,upper(r))*b
        F=ext(S0+s,B0+b,l,x,14)
        if F>=goal+gamma*price(7,x,y,r):return 1
        if h>=13:return 0
        m=(l+r)/2
        a=visit(l,m,h+1)
        b=visit(m,r,h+1) if a else 0
        return a+b if b else 0
    if w0<0 and upper(y)<=x:
        gamma=Q(101,100)*(goal-base)/(-w0)
        m=visit(C0,upper(y)) if visit(upper(y),upper(y),13) else 0
        if m:return 1,m
    assert depth<19,('short',float(x),float(y),float(base),float(goal))
    m=(x+y)/2
    i,j=short(x,m,depth+1)
    k,l=short(m,y,depth+1)
    return i+k,j+l

def incidence(x,y,transition,depth=0):
    medium=y<=H and x<H
    uniform=x==J
    z0,z1=(C0,upper(H)) if transition else (upper(H),upper(y))
    if medium:z0,z1=C0,upper(y)
    def visit(i,j,l,r,h=0):
        j=min(j,upper(r))
        if j<i:return 0
        l=max(l,4/(4-i))
        if uniform:
            s=S0
            correction=0
        else:
            s=S0+slope(5,j)*(i-B0)
            a=alpha*price(7,x,y,r)+eta*price(6,l,r,j)
            correction=-max((2-y)*a,(2-x)*a)
            if medium:
                correction=-2310*price(7,x,y,r)-4135*price(6,l,r,j)-mu*cost(y)
        v=ext(s,i,l,x)-P+correction
        if v<=0 and i>Q(182,100) and not uniform and h>=8 and upper(j)<=i:
            def booster(a,d,t=0):
                if ext(a,i,l,x)-P+correction>6720*price(5,i,j,d):return True
                if t>=8:return False
                m=(a+d)/2
                return booster(a,m,t+1) and booster(m,d,t+1)
            assert max(0,1-7*(i-B0))==0
            if booster(S0,upper(j)):return 1
        if v>0:
            if not transition:return 1
            w2=max(l-j,r-upper(r))*(x-r)
            beta=arb((x-r)/(r-i)).sqrt().atan()

            beta0=arb((H-4/(4-i))/(4/(4-j)-j)).sqrt().atan()
            beta1=arb((H-l)/max(l-j,r-upper(r))).sqrt().atan()
            gamma=(K-1)*arb.pi()/(10*K)
            credit=((K-1)*(arb.pi()/2-gamma-beta0-beta1)).max(arb(0))
            price1=2*gamma-credit
            price2=gamma.max((K-1)*(2*arb.pi()/5-beta))
            target=mu*max(0,1-7*(i-B0))*price1.min(price2).max(gamma/2)
            if arb(w2).sqrt()*v>=target: return 1
        if h>=28:
            if depth>=17 or uniform:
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
    return incidence(x,m,transition,depth+1)+incidence(m,y,transition,depth+1)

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
    print('short',short(A0,Q(1855,1000)),flush=True)
    print('medium',incidence(Q(1855,1000),H,False),flush=True)
    assert ext(S0,B0,C0,J)>P
    print('tail',incidence(J,J,True),flush=True)
    print('other',incidence(H,J,False),flush=True)
    print('transitions',incidence(H,J,True),flush=True)
    d=density(Q(P,10**6))
    print('7D PASS',ext.cache_info(),'fraction',Q(P,10**6),'endpoint',d,float(d))
    return d

if __name__=='__main__':
    assert __debug__
    assert verify()==Q(316173759,10**9)
