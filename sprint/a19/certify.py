"""Exact dihedral-angle and conditional volume checks. Use Python with assertions."""
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
from math import isqrt
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from sprint.a02.certify import Q, rat, lower as exterior, minimum_slope
from sprint.a19.moments import catalan

CONFIG={
 5: ('1.69','1.820','6','0.0065','3.7e-6','3.3e-6','6.25e-6','0.504437299023206166','1.820','0'),
 6: ('1.67','1.890','4.5','0.0053','5.95e-5','4.3e-5','5.8e-6','0.400340550250618','1.94','1.20e-4')
}
def root(q):
    r=Q(isqrt(int(10**32*q)),10**16)
    assert 0<=r and r*r<=q
    return r

def round_down(q, grid=10**9):
    result=Q(int(q*grid),grid)
    assert 0<=result<=q
    return result

def next_radius(q):
    return 4-4/q

def slope(m,y):
    # Lower coefficient of the barycentric chord.
    r2=1-Q(2*(m-1),m)/y
    g=10**10
    r=Q(1+isqrt(int(r2*g*g)),g)
    assert r*r>=r2>0 and r<1
    return (m+1)*(2/y-1)*(1-r)

def extra(n,R,y):
    d,b=[Q(2*j,j+1) for j in (n-3,n-2)]
    high=next_radius(next_radius(y))
    clip=min(1,(R-d)/(next_radius(high)-d))
    assert 0<clip<=1 and y>R and 40*(y-R)<=23*(y-d)
    return Q(3,4)*clip*slope(n-2,high)/(y-d)

def verify(n, config=None):
    if not __debug__: raise RuntimeError("Enable assertions")
    R,H,K,e,p,mu,nu,li,J,M=map(rat,config or CONFIG[n])
    d,b,c,a=[Q(2*j,j+1) for j in range(n-3,n+1)]
    assert a<H<2 and c<H and b<R<H and 0<p<1 and mu>0 and nu>=0 and K>1
    assert H<=J<2 and M>=0
    minimum_slope(n,Fraction(str(R)),Fraction(str(J)))
    if n==6:
        assert sum((R-s)/(J-s) for s in (0,1,Q(4,3),Q(3,2)))>2
    gamma=Q(22,70)*(K-1)/K
    assert 0<gamma<1 and gamma**3 < 3*e*(1-gamma**2) and n*e<1
    k=Q(309,1000)
    assert (Q(5828,1000)-3)**2<8
    assert (1+4*k)**2<5
    z0=((K-1)*k+e)/K

    def cost(x,y):
        # Linear hinge-excess term with coefficient nu.
        h=n-1
        E0=4*(3-b)*(x-a)/(x-b)
        E1=(n+1)**2*(y-a)
        A=(1-(h-1)*e)/(h*y)
        L=A*(h-1)**2-(2*A*(h-1)-1/(2-y))**2/(4*(A+1/(2-y)))
        base=-nu*min(L*E0,L*E1)/2
        # Exact one-variable maximization in the hinge excess.
        r=h*h*(y-b)
        U=1-z0
        V=2*z0*(2-y)*h*h
        cap=max(0,mu*(U-V/r))
        if nu*(U-V/r)>mu*V/r**2:
            prod=nu*U*V*(mu+nu*r)
            rprod=root(prod)
            cap=U*(mu+nu*r)+nu*V-2*rprod
        # Positive cosine sum using an upper bound on the inverse entries.
        t=1-y/2
        u=(1-h*t)/2
        s0=Q(1,n+1)
        Dmin=s0*n*n/y
        Dmax=(u/(t*(s0+u-t))-s0/(1-x/2))/2
        assert Dmax>=Dmin
        rho=min(1,Q(5828,1000)*t)
        w=K*cap*rho-mu*(1-n*e)
        return base+max(w*Dmin,w*Dmax)/2+K*cap*(1-rho)*n*s0/(4*t)

    @lru_cache(maxsize=16384)
    def f(x,b1,c1):
        assert b<=b1<R and b1<c1<=x
        method=catalan if n==5 or c1<=R else exterior
        return round_down(method(n,x,R,b1,c1),10**15)

    def transfer(z):
        return slope(n-1,z)*(z-c)

    def short(x,y):
        goal=p+cost(x,y)
        if goal<=0: return True
        if x<=R: return False
        t=1-y/2
        u=(1-(n-1)*t)/2
        s0=Q(1,n+1)
        assert 0<t<s0<u<1
        high=4-4/y
        X=round_down(x)
        @lru_cache(None)
        def value(s):
            z=max(c,x*(1-(s/(1-s))**2))
            assert c<=z<=high
            b1=b+min(transfer(z),transfer(high))
            return (1+extra(n,R,y)*(b1-b))*f(X,round_down(b1),max(c,round_down(z)))

        # Affine minorant after multiplying by the omission weight s.
        if value(s0)<goal: return False
        left=[(t,s0)]
        right=[(s0,u)]
        for _ in range(120):
            U,l,r=min(((value(r)-goal)/(s0/l-1),l,r) for l,r in left)
            assert U>=0
            L,j,h=max(((goal-value(h))/(1-s0/j) if j>s0 else
                       (U+1 if value(h)<goal else 0),j,h) for j,h in right)
            if L<=U:
                assert all(value(v)>=goal+max(0,L)*(s0/w-1)
                           for w,v in left+right)
                return True
            if (value(l)-goal)/(s0/l-1)<(goal-value(h))/(1-s0/h):
                return False
            if (r-l)/(s0-l)>(h-j)/(h-s0):
                m=(l+r)/2
                left.remove((l,r))
                left.extend([(l,m),(m,r)])
            else:
                m=(j+h)/2
                right.remove((j,h))
                right.extend([(j,m),(m,h)])
        return False

    def visit(x,y,depth=0):
        if short(x,y): return 1
        assert depth<19, (n,'short',float(x),float(y),float(cost(x,y)))
        m=(x+y)/2
        return visit(x,m,depth+1)+visit(m,y,depth+1)

    # Long flags at the transitions between short and long corners.
    z=4-4/H
    assert f(J,b,c)>p
    assert f(H,b,z)>p+M*(1/((n+1)*(1-J/2))-1)
    def kernel(q,i,l):
        m=n-2
        N=12
        total=0
        for k in range(N):
            W=i+(l-i+(q-l)/3)*Q(2*k+1,2*N)
            if W<=R: continue
            P=[(W-R)/(W-Q(2*j,j+1)) for j in range(m)]
            A=1/(1+root(1-P[-1]))
            B=sum(P)
            C=sum((m-1-j)*w for j,w in enumerate(P))
            D=sum((m-1-j)*w*w for j,w in enumerate(P))
            mean=1+(C/2-A*B)/(m+1)-A*(B*C+D)/(2*(m+1)*(m+2))
            for w in P: mean*=w
            total+=round_down(mean,10**15)
        return total*Q(n*(n-1),2**(n-1)*N)

    def transition(i,j,l,r,q,M,depth=0):
        j=min(j,4-4/r)
        if i>j: return 0
        l=max(l,4/(4-i))
        z0=(H-i)/(4-H-i)
        gap=z0/root(1-z0*z0)
        assert 0<gap<Q(157,100)
        delta=min((K-1)/(4*K+1),gap/(Q(157,100)-gap))
        # Lower bound for beta via the sine and the complementary arctangent.
        v=1/root((q-r)/(r-i))
        beta=max(root((q-r)/(q-i)),Q(157,100)-v+v**3/3-v**5/5)
        goal=p+M*((1+1/root((q-r)/q))/(n+1)-1)
        price=delta*(Q(22,7)-beta)*(mu+nu*(n-1)**2*(j-b))
        weight2=max(l-j,r-4+4/r)*(q-r)
        def ok(base):
            return base>goal and weight2*(base-goal)**2 >= price**2
        if ok(f(q,min(i,R-Q(1,10000)),l)) or ok(kernel(q,i,l)):
            return 1
        assert depth<40,(n,'transition',float(q),float(i),float(l),float(goal),float(price))
        if j-i>r-l:
            m=(i+j)/2
            return transition(i,m,l,r,q,M,depth+1)+transition(m,j,l,r,q,M,depth+1)
        m=(l+r)/2
        return transition(i,j,l,m,q,M,depth+1)+transition(i,j,m,r,q,M,depth+1)

    nt=transition(b,4-4/z,c,z,H,M)
    if M>0: nt+=transition(b,4-4/z,c,z,J,Q(0))
    print(n,'transition boxes',nt,flush=True)
    ns=visit(a,H)
    bound=li*(1-p)
    print(n,'PASS',ns,'short intervals',f.cache_info(),
          'p',p,'upper',bound,float(bound),flush=True)
    return bound

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    assert verify(5)<rat('0.504435432605200')
    assert verify(6)<rat('0.400316729987879')
