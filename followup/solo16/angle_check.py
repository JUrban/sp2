"""Arithmetic for the extended one-gap theorem. Python 3 standard library only."""
from fractions import Fraction as Q
from math import comb,factorial,isqrt
from pathlib import Path
from functools import lru_cache
import json
from even_check import need,positive_ray,polynomials,evaluate

n,top,Z,f=2129,2180,33,53900
delta=Q(1,40)
alpha,beta=Q(6,25),34
eta=1-alpha
def ceil(x):return -((-x)//1)
def upper_root(x,scale=10**5):
    return Q(isqrt(int(scale*scale*x))+1,scale)

def fourier():
    z=json.loads(Path(__file__).with_name('angle.json').read_text())
    d=len(z)-1
    need(d==49 and all(type(x)==int for x in z))
    p,h=polynomials(z)
    need(h[0]>0 and evaluate(p,16)>0)
    r=4*(6-2*delta)
    a,b=r.numerator,r.denominator
    neg=[-sum(comb(j,i)*p[j]*a**(j-i)*b**(d-j) for j in range(i,d+1)) for i in range(d+1)]
    print("Fourier, physical rays",positive_ray(h),positive_ray(neg))
    def atan(k,j):return sum(Q((-1)**i,(2*i+1)*k**(2*i+1)) for i in range(j))
    pi=Q(3141592653589793,10**15)
    need(16*atan(5,14)-4*atan(239,5)>pi)
    val=(h[0]*(pi/2)**8/16-p[0])*sum(Q(8**i,factorial(i)) for i in range(50))/evaluate(p,16)
    need(val>2*(n-1))
    print("Number of shortest vectors >",val*10000//1,"/10000")

# Degree at most six in t, using x=t^2 for even polynomials.
def add(*args):
    return [sum(v*p[j] for v,p in args if j<len(p)) for j in range(max(len(p) for v,p in args))]
def lin(v):return [Q(v)]
def sq(p):return [p[i//2] if i%2==0 else Q(0) for i in range(2*len(p)-1)]
def positive(p,l,r):
    m=len(p)-1
    # Convert p(l+(r-l)y) to its Bernstein coefficients.
    u=[(r-l)**i*sum(p[j]*comb(j,i)*l**(j-i) for j in range(i,m+1)) for i in range(m+1)]
    b=[sum(u[j]*Q(comb(i,j),comb(m,j)) for j in range(i+1)) for i in range(m+1)]
    def test(b,age):
        if min(b)>=0:return
        need(age<40 and b[0]>=0 and b[-1]>=0,l,r,p,b,age)
        lo,hi=[],[]
        while b:
            lo.append(b[0]);hi.append(b[-1])
            b=[(u+v)/2 for u,v in zip(b,b[1:])]
        test(lo,age+1);test(hi[::-1],age+1)
    test(b,0)

# Generate all normalized polynomials to avoid relying on tabulated constants.
def zonals(dim,scale):
    s=[[Q(1)],[Q(0),Q(1,scale)]]
    for j in range(1,6):
        s.append(add((Q(2*j+dim-2,(j+dim-2)*scale),[0]+s[-1]),(-Q(j,j+dim-2),s[-2])))
    return s
Y=zonals(16,4)
P=[row[::2] for row in Y[::2]]
def harm(c):
    return add(*zip(c,P))
a=[Q(1,3072),Q(255,11264),Q(85,384),Q(323,704)]
b=[Q(5,768),Q(57,256),Q(17,24),Q(0)]
g=[Q(383,43200),Q(83,10560),Q(0),Q(10013,7425)]
D,G=harm(a),harm(g)

def bounds():
    need(D==[Q(0),Q(1,1024),Q(-5,4096),Q(1,4096)])
    need(harm(b)==[0,Q(-1,256),Q(1,256),0])
    need([evaluate(G,i*i) for i in (0,1,2,4)]==[Q(1,240),Q(1,72),0,Q(983,720)])
    need(delta<Q(1,3) and 4<1+4/(1+delta)<5<1+4/(1-delta)<6)
    need(Q(1,15)-Q(1,25)==Q(1,36)*(1-Q(1,25)))
    e=[Q(0),Q(1,36),Q(-2,36),Q(1,36)]
    mu,lam,rho,sig=Q(44,100000),Q(-1,10000),Q(206,100),Q(85,10000)
    # Real variable t on the bands where the absolute inner product is fractional.
    for i in range(16):
        lo,hi=(1-delta,1+delta) if i else (0,1-delta)
        gap=add((1,lin(Q(1,2*i) if i else Q(1,2))),(-1,G))
        rel=[-1,1] if i else [0]
        positive(add((mu,sq(gap)),(-1,sq(D)),(lam*(i-1),rel)),lo,hi)
        positive(add((rho,gap),(-1,lin(int(i==0)))),lo*lo,hi*hi)
        positive(add((sig,gap),(-1,e)),lo*lo,hi*hi)
        positive(add((Q(1,4),gap),(-1,lin(delta**2 if i else Q(1,9)))),lo*lo,hi*hi)
    def slack(l):return 65535-l-g[0]*l*l+l*sum(g)
    def energy(l):return Q(l*(2160-l),3072)+mu*slack(l)
    need(n>1080 and 2*n*g[0]+1>sum(g))
    need(energy(top)<0 and energy(n)<Z and slack(n)*rho<f and slack(n)*sig<223 and slack(n)<26128)
    need(65536-slack(n)>32768 and 16<3*(6-2*delta))
    print("Class slack <",ceil(slack(n)),"energy <",Z,"F count <",f,"squared error <",223)
    print("Shortest lines range",n,top-1)

def link():
    H=zonals(15,1)
    J=add((Q(243,1190),lin(1)),(-Q(189,10),H[3]),(-Q(1296,85),H[4]))
    need([evaluate(J,v) for v in [-1,Q(-1,3),0,Q(1,3),1]]==[Q(27,7),0,0,1,-Q(1188,35)])
    positive(add((1,J),(1,lin(alpha-Q(243,1190)))),-delta/3,delta/3)
    need(beta>=Q(1188,35))

def cap(m):
    l=55-beta
    return min(m-1,(m+beta)/(2-alpha),(upper_root(l*l+4*eta*56*(m-1))-l)/(2*eta))
@lru_cache(None)
def kernel(k):
    u=(1+delta)**2/16
    diff=u-Q(1,16)
    H=[(1-k*diff)*v+k*w-diff*(1-k*Q(3,16))*j for v,w,j in zip(b,a,[Q(1,16),Q(15,16),0,0])]
    h=harm(H)
    need(H[0]>0 and h[0]==0 and h[3]==k/4096 and
         h[1]==-u*(1-k/4)/16 and h[2]==(1-k*(u+Q(1,4)))/256)
    need(k<0 and evaluate(h,4)>0)
    R=harm([0]+[v*v/w for v,w in zip(H[1:],a[1:])])
    r0=max(R[0],evaluate(R,(1+delta)**2))
    r1=evaluate(R,4)
    positive(add((1,lin(r0)),(-1,R)),0,(1+delta)**2)
    return H[0],evaluate(h,16),evaluate(h,4),evaluate(R,16),r0,r1

def lower(m):
    # All rows are valid on subsets of cardinality m.
    K=cap(m)
    result=0
    for j in range(12,41):
        c,p,q,r4,r0,r1=kernel(Q(-j,10))
        V=(r4+(m-1)*r0+max(0,r1-r0)*K)/m
        r=(n*c-p-upper_root(Z*V))/q
        result=max(result,r)
    # Degrees are even by the involution.
    return Q(2*ceil(m*result/2),m)

def increase(m,v):
    # A has size m, at least v edges per vertex going into B, and A is contained in B.
    need(2*(56*(m-1)+784/eta)+(1+beta)*(v-28/eta)>0)
    return ceil(max(m,1+v,m*eta*(v+28/eta)**2/(56*(m-1)+(1+beta)*v+784/eta)))

def proof():
    deg=[Q(0)]+[lower(m) for m in range(1,401)]
    for j in range(1,401):
        # The lower bound at size j also bounds averages on every larger set.
        deg[j]=max(deg[j],deg[j-1])
    print("Degrees at 1, 10, 50, 100, 200, 300",*(deg[m] for m in [1,10,50,100,200,300]))
    sizes=[1]
    steps=3
    need(2**steps*delta<Q(1,3))
    for j in range(steps):
        m=sizes[-1]
        sizes.append(increase(m,deg[m]/2))
    print("Successive lower counts of large row errors",sizes)
    mult=sizes[-1]
    bad=(f-1)//mult
    need(bad<=400)
    print("Bad rows at most",bad)
    for m in range(1,bad+1):
        v=deg[m]/2
        if cap(m)<v:continue
        upper=m*(m-1)-m*(eta*v*v+(55-beta)*v)/56
        need(2*m*mult-upper>=f,'closure',m,upper)
    print("Closure of good rows verified")

    # Signed adjacency and cubic kernel.
    y=[Q(1,800),Q(357,8800),Q(119,400),Q(2907,4400)]
    need(harm(y)==[sum(Y[3][j]*Y[3][2*k-j] for j in range(4) if 0<=2*k-j<4) for k in range(4)])
    need(add((Q(80,9),Y[3]),(Q(10,9),Y[1]))==[0,Q(-1,6),0,Q(1,6)])
    upper=Q(80,9)*(Q(top,800)+upper_root(Z*max(s/t for s,t in zip(y[1:],a[1:]))))-10+upper_root(Q(223))
    # Piecewise linear majorant by chords of 4(L-d)/(d+4), vanishing past L.
    knots=[deg[1],140,165,180,190,200,210,220,225]
    need(0<knots[0]<knots[1] and deg[-1]>=knots[-1])
    L=knots[-1]
    def phi(d):return 4*Q(L-d,d+4)
    slopes=[(phi(v)-phi(u))/(v-u) for u,v in zip(knots,knots[1:])]+[0]
    low=Q(L)
    ds=[]
    for i,t in enumerate(knots[1:]):
        w=slopes[i+1]-slopes[i]
        need(w>=0)
        mx=max(m*(t-deg[m]) for m in range(len(deg)))
        low-=w*mx
        ds.append(mx)
    print("Hinge deficits",*ds)
    print("Weighted degree lower vs twice spectral upper, in thousandths",low*1000//1,ceil(upper*2000))
    need(low>2*upper)

    # Frames, the approximation by an even form and perfection.
    def frame(c):
        return n*(Q(1,16)-c/96)-upper_root(Z*((Q(15,16)-c*Q(9,32))**2/a[1]+(c*Q(17,24))**2/a[2]))
    need(harm([Q(1,96),Q(9,32),Q(17,24),0])==[0,0,Q(1,256),0])
    allmin=frame(Q(0))
    c=Q(9,5)
    goodmin=frame(c)-bad/(4*c)
    need(min(allmin,goodmin)>0)
    need(Q(26128,4)<4*allmin*goodmin)
    print("Frame eigenvalues above",allmin//1,goodmin//1)
    var=Z*Q(15,16)/a[1]
    osc=Z*(Q(15,16*25)/a[1]+Q(17,24)/a[2])
    need(Q(n,144)-upper_root(osc)>var/n)
    print("Perfection comparison passed")

if __name__=="__main__":
    fourier()
    bounds()
    link()
    proof()
