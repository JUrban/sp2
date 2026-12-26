"""Exact dihedral-angle and conditional volume checks. Use Python with assertions."""
from decimal import Decimal, localcontext
from functools import lru_cache
from pathlib import Path
from math import isqrt
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from fractions import Fraction
from flint import fmpq as Q
from sprint.a19.moments import catalan, strip

def rat(value):
    exact=Fraction(value)
    return Q(exact.numerator,exact.denominator)

# R, H, K, e, p, mu, nu, cropped-cell bound, J, long-vertex correction.
CONFIG={
 5: ('1.69','1.840','5.26','0.0061','8e-6','6.8e-6','11.3e-6','0.504437299023206166','1.840','0'),
 6: ('1.67','1.8908','3.79','0.0044','8e-5','55e-6','14.44e-6','0.400340550250618','1.94','212e-6')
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
    d=Q(2*(n-3),n-2)
    high=next_radius(next_radius(y))
    clip=min(1,(R-d)/(next_radius(high)-d))
    assert 0<clip<=1 and y>R and 40*(y-R)<=23*(y-d)
    s=root((R-d)/(y-d))
    gain=3*s*(1+s)/(2*(1+s+s*s))
    return gain*clip*slope(n-2,high)/(y-d)

def verify(n, config=None):
    if not __debug__: raise RuntimeError("Enable assertions")
    R,H,K,e,p,mu,nu,li,J,M=map(rat,config or CONFIG[n])
    b,c,a=[Q(2*j,j+1) for j in range(n-2,n+1)]
    assert a<H<2 and c<H and b<R<H and 0<p<1 and mu>0 and nu>0 and K>1
    assert H<=J<2 and M>=0
    S=sum((R-Q(2*j,j+1))/(J-Q(2*j,j+1)) for j in range(n-2))-Q(1,2)
    assert S>1 and S*(S-1)>Q(3*(n-2),8)
    assert S+Q(1,2)>2 and n in (5,6)
    gamma=Q(22,70)*(K-1)/K
    assert 0<gamma<1 and gamma**3 < 3*e*(1-gamma**2) and n*e<1
    k=Q(309,1000)
    assert (Q(5828,1000)-3)**2<8
    assert (1+4*k)**2<5
    eta=nu if n==5 else -mu/8
    assert eta<=nu and mu+eta*(n-1)**2*(H-b)>0

    def cost(x,y):
        """Upper bound on the mean angular assignment above p over [x,y]."""
        h=n-1
        # Exact one-variable maximization in the hinge excess.
        r=h*h*(y-b)
        # First and second angular multipliers are mu+nu F and (K-1)(mu+eta F).
        v=2*(2-y)*h*h
        U0=mu*(1-e)+(K-1)*mu*(1-k)
        U1=nu*(1-e)+(K-1)*eta*(1-k)
        V0=v*(mu*e+(K-1)*mu*k)
        V1=v*(nu*e+(K-1)*eta*k)
        cap=max(0,U0-V0/r)
        if U1*r*r>V0+V1*r:
            limit=U0+U1*r+V1
            cap=max(0,limit-2*root(U1*(V0+V1*r)))
        t=1-y/2
        u=(1-h*t)/2
        s0=Q(1,n+1)
        # Pass part of the positive-cosine budget back to each hinge edge.
        tx=1-x/2
        E1=(n+1)**2*(y-a)
        bmax=next_radius(next_radius(y))
        Fmax=h*h*(bmax-b)
        A=(1-(h-1)*e)/(h*y)
        B=1/(2-y)
        aa=A+B
        bb=2*A*(h-1)-B
        cc=A*(h-1)**2
        # Partition D_kl and use the exact weighted degree constraints on m.
        def min_ratio(lo,hi,coef):
            if coef*hi**2<=cc: return coef*hi+bb+cc/hi
            if coef*lo**2>=cc: return coef*lo+bb+cc/lo
            return 2*root(coef*cc)+bb

        count=144
        least=None
        assert V0+V1*r>0 and E1>0
        dmax=4*(1-t/u)
        assert 0<dmax<min(4,r)
        cut=1/(2*tx*(2*u-t))
        for i in range(count):
            dmin=dmax*i/count
            dhigh=dmax*(i+1)/count
            disc=16*u*u-(4+dhigh)*u*(tx+2*u)
            hi=min(2*u,(16*u-4*root(max(0,disc)))/(4+dhigh))
            lo=2*t
            assert hi>=lo
            gain=(4-dhigh)/8
            split=tx/gain
            candidates=[]
            if lo<=split: candidates.append(min_ratio(lo,min(hi,split),aa))
            if hi>=split: candidates.append(min_ratio(max(lo,split),hi,aa+cut*gain)-cut*tx)
            ratio=min(candidates)
            rate=nu*ratio
            if ratio>0 and cap>0 and dmin>0:
                derivative=U1-(V0+V1*r)/(r-dmin)**2
                if derivative<0:
                    value=U0+U1*dmin-(V0+V1*dmin)/(r-dmin)
                    assert cap>=value
                    denom=4*bmax-4-dmin
                    assert denom>0
                    bound=Fmax-max(0,dmin-2*h*(bmax-b))**2/denom
                    assert bound>0
                    credit=min(cap/min(E1,bound),(cap-value)/dmin,-derivative)
                    rate+=credit*ratio
            if least is None or rate<least: least=rate
        base=-2*min(least*(1-(n+1)*tx),least*(1-(n+1)*t))
        # Positive cosine sum using an upper bound on inverse entries.
        Dmin=s0*n*n/y
        Dmax=(u/(t*(s0+u-t))-s0/(1-x/2))/2
        assert Dmax>=Dmin
        rho=min(1,Q(5828,1000)*t)
        w=cap*rho-mu*(1-n*e)
        return base+max(w*Dmin,w*Dmax)/2+cap*(1-rho)*n*s0/(4*t)

    @lru_cache(maxsize=16384)
    def f(x,b1,c1):
        assert b<=b1<R and b1<c1<=x
        method=catalan if c1<=R else strip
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
        F=(n-1)**2*(j-b)
        first=mu+nu*F
        second=(K-1)*(mu+eta*F)
        angular=first*second/(4*second+5*first)
        if eta<0 and 4*second**2*nu+5*first**2*(K-1)*eta<0:
            # Positive homogeneous concave harmonic price. Use the tangent
            # with slope ratio evaluated just below the maximum.
            ratio=root(-5*(K-1)*eta/(4*nu))
            angular=mu*(4*ratio**2+5*(K-1))/(4*ratio+5)**2
        angular=min(angular,first*gap/(Q(157,100)-gap))
        # Lower bound for beta via the sine and the complementary arctangent.
        v=1/root((q-r)/(r-i))
        beta=max(root((q-r)/(q-i)),Q(157,100)-v+v**3/3-v**5/5)
        goal=p+M*((1+1/root((q-r)/q))/(n+1)-1)
        price=angular*(Q(22,7)-beta)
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
    if J>H: nt+=transition(b,4-4/z,c,z,J,Q(0))
    print(n,'transition boxes',nt,flush=True)
    ns=visit(a,H)
    bound=li*(1-p)
    with localcontext() as ctx:
        ctx.prec=50
        endpoint=Decimal(int(bound.p))/Decimal(int(bound.q))
        assert rat(endpoint)==bound
    print(n,'PASS',ns,'short intervals',f.cache_info(),
          'p',p,'upper',bound,endpoint,flush=True)
    return bound

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    assert verify(5)<rat('0.504433263524814')
    assert verify(6)<rat('0.400308523006598')
