"""Second rational implementation of the reciprocal and weighted estimates."""
import sys
from flint import fmpq as Q
from math import comb, factorial, lcm, prod, isqrt
from itertools import product
from collections import Counter
from functools import lru_cache

R=Q(81,50)
REG=[Q(2*i,i+1) for i in range(8)]
S,B,C,A=REG[4:]
RECIP='--weighted' not in sys.argv
FINAL=RECIP and '--reciprocal' not in sys.argv
if FINAL:
    H,J=Q(939,500),Q(99,50)
    P,MU,ALPHA,ETA=915,416,16270,42000
elif RECIP:
    H,J=Q(939,500),Q(99,50)
    P,MU,ALPHA,ETA=820,345,16400,39300
else:
    H,J=Q(1873,1000),Q(49,25)
    P,MU,ALPHA,ETA=700,265,15100,28900
K,e,k=Q(37,20),Q(11,10000),Q(309,1000)
Z=((K-1)*k+e)/K
D=(K-1)/(4*K+1)
LOW=Q(3141592,1000000)
HIGH=Q(3141593,1000000)
SCALE=10**14
U=2000

def trunc(v,m=10**9):
    return Q(int(v*m),m)

def root(v):
    assert v>=0
    return Q(isqrt(int(v*10**18)),10**9)

def atan(x,n):
    assert 0<=x<=1
    return x*sum((-x*x)**j/(2*j+1) for j in range(n))

def angle(t,plus):
    # Bound atan(sqrt(t)) via its difference from pi/4.
    v=root(t)+Q(int(plus),10**9)
    z=(v-1)/(v+1)
    n=7 if (z>=0)==plus else 8
    return (HIGH if plus else LOW)/4+(atan(z,n) if z>=0 else -atan(-z,n))

def slope(n,y):
    # Rational underestimate using a lower numerator and upper denominator.
    t=(2-y)/y
    r=root((y-REG[n-1])/y)
    return trunc(t*(n*n-1)*(t+r)/(1+n*(r+Q(1,10**9))))

def prior(y):
    return 4*(y-1)/y

def coeffs(m):
    # Coefficient times i! j! k! times 4^(i+j+k) and (5+m)!/(5+i+j+k)!.
    for i,j,k in product(range(m+1),repeat=3):
        n=i+j+k
        if n>m:continue
        odd=prod(2*(k+j+l)+3 for l in range(i))
        w=comb(2*k,k)*comb(k+j,j)*odd*2**(i+2*j)*factorial(j)*factorial(k)
        yield i,j,k,w*(factorial(5+m)//factorial(5+n))

def samples(m=13):
    weights=list(coeffs(m))
    assert len(weights)==comb(m+3,3)
    values=[0]*(int(U*R)+2)
    for index in range(len(values),int(J*U)+1):
        w=Q(index,U)
        p=[(w-R)/(w-v) for v in REG[:4]]
        d=lcm(*(int(v.q) for v in p))
        x,y,z,t=[int(v*d) for v in p]
        powers=[[v**l for l in range(m+1)] for v in (x,y,z,4*d)]
        total=0
        for i,j,k,h in weights:
            n=i+j+k
            mon=powers[0][i]*powers[1][j]*powers[2][k]*powers[3][m-n]
            total+=h*mon*((n+5)*d-(i+1)*x-(j+1)*y-(k+1)*z-t)
        v=315*prod(p)*Q(total,d*(4*d)**m*factorial(5+m))
        g=index-1-int(U*R)
        values.append(int(v*SCALE/(1+Q(13*(g+1)**4,8*g**6))))
    assert all(0<=a<=b and a+c>=2*b for a,b,c in zip(values,values[1:],values[2:]))
    return values

@lru_cache(None)
def mesh(d):
    cells=Counter(tuple(sorted(t,reverse=True)) for t in product(range(d),repeat=3))
    out=[]
    for t,count in cells.items():
        moments=[]
        for i,u in enumerate(t):
            r=1+sum(x==u for x in t[i+1:])
            n=t.count(u)
            v=u*u+Q(2*r*u,n+1)+Q(r*(r+1),(n+1)*(n+2))
            assert int(60*v)==60*v
            moments.append(int(60*v))
        x,y,z=moments
        out.append((60*d*d-x,x-y,y-z,z,count))
    return out

@lru_cache(maxsize=16384)
def exterior(s,b,c,q,d=11):
    assert S<=s<=b<=c<=q<=J
    den=10**8
    x,y,z,t=(int(v*den)*U for v in (s,b,c,q))
    total=0
    h=den*60*d*d
    for i,j,k,l,v in mesh(d):
        r,w=divmod(x*i+y*j+z*k+t*l,h)
        total+=v*(TABLE[r]*h+(TABLE[r+1]-TABLE[r])*w)
    return Q(total*10**6,6*h*d**3*SCALE)

def check_constants():
    # Machin's identity, with direct tangent check.
    u=Q(1,5); v=Q(1,239)
    tan2=2*u/(1-u*u)
    tan4=2*tan2/(1-tan2*tan2)
    assert 0<tan2<1 and (tan4-v)/(1+v*tan4)==1
    assert LOW<16*atan(u,10)-4*atan(v,5)
    assert HIGH>16*atan(u,9)-4*atan(v,4)
    gamma=HIGH*(K-1)/(10*K)
    assert gamma<1 and gamma**3<3*e*(1-gamma**2)
    assert k>0 and (4*k+1)**2<5 and 0<Z<Q(1,7)
    assert (Q(582,100)-3)**2<8 and Q(582,100)*(1-A/2)<1
    w=Q(183,100)
    cap=K*(1-Z*(4-w-B)/(w-B))
    assert cap>1 and cap*9>112*(w-A)
    assert K*(1-Z)>max(1,7*(w-B))
    assert sum((R-r)/(J-r) for r in REG[:4])>1

def charge(n,x,y,c):
    v=root(max(0,1-c/x))
    w=max(1-y/2,v/(1+v))
    return 1/((n+1)*w)-1

def conditional(x,y,goal):
    if prior(y)>x:return False
    f=exterior(S,B,C,x,15)
    if f>=goal:return True
    w=charge(7,x,y,C)
    if w>=0:return False
    g=(f-goal)/w*Q(51,50)
    if FINAL:
        c=prior(y)
        db=(c-C)*slope(6,c)
        ds=db*slope(5,prior(c))
        g=(exterior(S+ds,B+db,c,x,15)-f)/(charge(7,x,y,c)-w)
        assert g>=0
        if f<goal+g*w:return False
    bins=[(C,prior(y),14)]
    while bins:
        i,j,h=bins.pop()
        b=(i-C)*slope(6,j)
        s=b*slope(5,prior(j))
        if exterior(S+s,B+b,i,x,15)>=goal+g*charge(7,x,y,j):continue
        if h<=0:return False
        m=(i+j)/2
        bins.extend([(i,m,h-1),(m,j,h-1)])
    return True

def short(x,y,depth=0):
    assert depth<20
    h=prior(y);v=prior(h)
    dc=(x-A)*slope(7,y)
    db=dc*slope(6,h)
    ds=db*slope(5,v)
    f=exterior(S+ds,B+db,C+dc,x,14)
    t=1-y/2
    m=K*(1-Z*(4-y-B)/(y-B))
    r=Q(291,50)*t
    assert 0<r<1 and r*m<1-7*e
    Dg=Q(49,8)/y
    cost=(7*e-1+r*m)*Dg/2+m*(1-r)*Q(7,32)/t
    if RECIP:
        if conditional(x,y,P+MU*cost):return 1
    elif f>=P+MU*cost:return 1
    z=(x+2*y)/3
    return short(x,z,depth+1)+short(z,y,depth+1)

def long(x,y,b0,b1,c0,c1,depth=0):
    b1=min(b1,prior(c1))
    c0=max(c0,4/(4-b0))
    if c1<c0 or b1<b0:return 0
    assert depth<52,(x,y,b0,b1,c0,c1)
    if c1<=x:
        shift=0
        s=S
        if x<J:
            shift=ALPHA*(slope(7,y)*(x-A)+C-c1)+ETA*(slope(6,c1)*(c0-C)+B-b1)
            if RECIP:
                pay=ALPHA*charge(7,x,y,c1)+ETA*charge(6,c0,c1,b1)
                shift=min((x-2)*pay,(y-2)*pay)
            if FINAL and y<=H:
                r=Q(291,50)*(1-y/2)
                m=K*(1-Z*(4-y-B)/(y-B))
                assert 0<r<1 and r*m<1-7*e
                Dg=Q(49,8)/y
                cost=(7*e-1+r*m)*Dg/2+m*(1-r)*Q(7,32)/(1-y/2)
                shift=-MU*cost-2310*charge(7,x,y,c1)-4135*charge(6,c0,c1,b1)
            s+=(b0-B)*slope(5,b1)
        excess=exterior(s,b0,c0,x)-P+shift
        if FINAL and excess<=0 and b0>Q(181,100) and x<J and prior(b1)<=b0:
            assert 7*(b0-B)>1
            stack=[(S,prior(b1),8)]
            while stack:
                a,d,h=stack.pop()
                if exterior(a,b0,c0,x)-P+shift>6720*charge(5,b0,b1,d):continue
                if h<=0:break
                m=(2*a+d)/3
                stack.extend([(a,m,h-1),(m,d,h-1)])
            else:return 1
        if excess>0:
            if FINAL and y<=H:return 1
            if c0>=prior(H) and c1>prior(H):return 1
            X=max(c0-b1,(2-c1)**2/c1)
            Y=x-c1
            beta=angle(Y/(c1-b0),False)
            theta=angle((H-c0)/X,True)+angle((H-4/(4-b0))*(4-b1)/(2-b1)**2,True)
            credit=max(0,(K-1)*LOW/5-(K-1-D)*theta/2)
            price=MU*max(0,1-7*(b0-B))*max(0,D*(HIGH-beta)-credit)
            if RECIP:
                gamma=(K-1)*HIGH/(10*K)
                price=MU*max(0,1-7*(b0-B))*max(gamma/2,D*(HIGH-beta)-2*credit)
            if FINAL:
                gamma=(K-1)*HIGH/(10*K)
                a=2*gamma-max(0,(K-1)*(LOW/2-gamma-theta))
                b=max(gamma,(K-1)*(2*HIGH/5-beta))
                price=MU*max(0,1-7*(b0-B))*max(gamma/2,min(a,b))
            if X*Y*excess**2>=price**2:return 1
    # Subdivide all three variables, accounting for the slow q dependence.
    if c1>x or 2*(y-x)>3*max(c1-c0,b1-b0):
        m=(x+y)/2
        a=long(x,m,b0,b1,c0,min(c1,prior(m)),depth+1)
        return a+long(m,y,b0,b1,c0,c1,depth+1)
    if c1-c0>=b1-b0:
        m=(c0+c1)/2
        a=long(x,y,b0,b1,c0,m,depth+1)
        return a+long(x,y,b0,b1,m,c1,depth+1)
    m=(b0+b1)/2
    a=long(x,y,b0,m,c0,c1,depth+1)
    return a+long(x,y,m,b1,c0,c1,depth+1)

def verify():
    global TABLE
    check_constants()
    TABLE=samples()
    print('kernel',len(TABLE),flush=True)
    if FINAL:
        mid=Q(371,200)
        print('short',short(A,mid),flush=True)
        print('medium',long(mid,H,B,prior(prior(H)),C,prior(H)),flush=True)
    else:
        print('short',short(A,H),flush=True)
    assert exterior(S,B,C,J)>P
    print('tail',long(J,J,B,prior(prior(H)),C,prior(H)),flush=True)
    print('large edges',long(H,J,B,prior(prior(J)),prior(H),prior(J)),flush=True)
    print('transitions',long(H,J,B,prior(prior(H)),C,prior(H)),flush=True)
    u=Q(316373955,10**9)
    A2=(u*105/(16*LOW**3))**4*(4*HIGH/7)**7*Q(16803837047543,200000000000000)**2
    assert A2<Q(1,10000)
    f0=Q(2805474856,10**13)
    if FINAL:
        d=Q(316173759,10**9)
        assert 0<d<u
        # Square the desired comparison after isolating the radical.
        margin=d/u*(1-f0)-(1-Q(P,10**6))
        assert margin>0 and margin**2>A2*(d*(u-d)/u**2)**2
        print('AUDIT PASS',d,exterior.cache_info())
        return
    h=(Q(P,10**6)-f0)*Q(100,101)
    assert (1-h)*(1-f0-h/100)>1-Q(P,10**6)
    assert (1-h)*u<Q(316204976063847 if RECIP else 316242565048599,10**15)
    print('AUDIT PASS',u*(1-h),exterior.cache_info())

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    verify()
