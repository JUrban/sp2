"""Exact dihedral-angle and conditional volume checks. Use Python with assertions."""
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from sprint.a02.certify import Q, rat, lower as exterior, minimum_slope

CONFIG={
 5: ('1.69','1.79','16','0.010','7.0e-7','7.2e-7','0.504437299023206166'),
 6: ('1.67','1.900','5','0.006','3.8e-5','2.85e-5','0.400340550250618')
}
def round_down(q, grid=10**9):
    result=Q(int(q*grid),grid)
    assert 0<=result<=q
    return result

def verify(n, config=None):
    if not __debug__: raise RuntimeError("Enable assertions")
    R,H,K,e,p,mu,li=map(rat,config or CONFIG[n])
    d,b,c,a=[Q(2*j,j+1) for j in range(n-3,n+1)]
    assert a<H<2 and c<H and b<R<H and 0<p<1 and mu>0 and K>1
    minimum_slope(n,Fraction(str(R)),Fraction(str(H)))
    if n==6:
        assert sum((R-s)/(H-s) for s in (0,1,Q(4,3),Q(3,2)))>2
    gamma=Q(22,70)*(K-1)/K
    assert 0<gamma<1 and gamma**3 < 3*e*(1-gamma**2) and n*e<1
    k=Q(309,1000)
    assert (1+4*k)**2<5
    z0=((K-1)*k+e)/K

    def cost(y):
        z=(y-b)/(4-y-b)
        cap=max(0,1-z0/z)
        return (-(1-n*e)*n*n/y + K*cap*n/(2-y))/(2*(n+1))

    @lru_cache(maxsize=16384)
    def f(x,b1,c1):
        assert b<=b1<R and b1<c1<=x
        return round_down(exterior(n,x,R,b1,c1),10**15)

    def transfer(z):
        return 4*(3-d)/(z-d)*(1-z/2)*Q(n-2,(n-1)**2)*(z-c)

    def short(x,y):
        goal=p+mu*cost(y)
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
            return f(X,round_down(b1),max(c,round_down(z)))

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
        assert depth<19, (n,'short',float(x),float(y),float(cost(y)))
        m=(x+y)/2
        return visit(x,m,depth+1)+visit(m,y,depth+1)

    # Long flags at the transitions between short and long corners.
    assert f(H,b,c)>p
    def transition(i,j,l,r,depth=0):
        j=min(j,4-4/r)
        if i>j: return 0
        base=f(H,b,l)
        if n==6:
            W=i+(l-i)/2+(H-l)/6
            if W>R:
                P=[(W-R)/(W-s) for s in (0,1,Q(4,3),Q(3,2))]
                kernel=Q(15,16)*(1-sum(P)/5)
                for v in P: kernel*=v
                base=max(base,kernel)
        weight2=max(l-j,r-4+4/r)*(H-r)
        if base>p and weight2*(base-p)**2 >= (2*mu*gamma)**2:
            return 1
        assert depth<40,(n,'transition',float(i),float(l),float(base))
        if n==6 and j-i>r-l:
            m=(i+j)/2
            return transition(i,m,l,r,depth+1)+transition(m,j,l,r,depth+1)
        m=(l+r)/2
        return transition(i,j,l,m,depth+1)+transition(i,j,m,r,depth+1)

    z=4-4/H
    nt=transition(b,4-4/z,c,z)
    print(n,'transition boxes',nt,flush=True)
    ns=visit(a,H)
    bound=li*(1-p)
    print(n,'PASS',ns,'short intervals',f.cache_info(),
          'p',p,'upper',bound,float(bound),flush=True)
    return bound

if __name__=='__main__':
    assert verify(5)<rat('0.504436945917097')
    assert verify(6)<rat('0.400325337309709')
