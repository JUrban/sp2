"""Directed perturbation checks for the local theorems. Run with assertions."""
from flint import fmpq as Q, arb as A, ctx
from itertools import permutations, product
from functools import lru_cache

assert __debug__
ctx.prec=128
pi=A.pi()
z=Q(1,10**10)  # allowed loss in any Hamming squared gap
slack=Q(1,10**8)  # angular width
R2=Q(1,2)
D=Q(3,5)
B=D**2
C=4*B
T=Q(5,4)
Y=T-z
K=R2-z
L=Q(8,5)
P=Q(51,50)
Qmax=Q(32,25)
one=Q(1)
b=B-1/pi
rA=Q(633,1000)**2
rS=Q(715,1000)**2
rI=Q(3,4)**2
inc=Q(111,1000)
amax=Q(53,50)
jmax=Q(36,125)
ordinary_clearance=jmax+inc
short_clearance=Q(11,20)
exception=Q(69,50)

@lru_cache(maxsize=50000)
def root(x):
    return A(x).sqrt()

def acos(v):
    if v>=1: return A(0)
    if v<=-1: return pi
    return v.acos()

def cosgap(x,y,c):
    return A(x+y-c)/(2*root(x*y))

@lru_cache(maxsize=50000)
def gap(x,y,c):
    return acos(cosgap(x,y,c))

@lru_cache(maxsize=50000)
def lower(p,q,c):
    v=cosgap(p[0],q[0],c)
    for x in p:
        for y in q: v=v.max(cosgap(x,y,c))
    return acos(v)

@lru_cache(maxsize=50000)
def phi(x,t=B):
    return A(0) if x>=4*t else root(x/(4*t)).acos()

def radius(x,y,c):
    return x*y*c/(4*x*y-(x+y-c)**2)

def charge(x,r=B):
    if x>=4*r:return A(0)
    return (B*phi(x,r)-root(x*(4*r-x))/4)/b

def box(p):
    return A(sum(p)/2,(p[1]-p[0])/2)

def prove(test,*rect,depth=0):
    if test(*rect):return 1
    assert depth<36,(test,rect)
    i=max(range(len(rect)),key=lambda i:rect[i][1]-rect[i][0])
    x,y=rect[i]
    m=(x+y)/2
    return sum(prove(test,*rect[:i],r,*rect[i+1:],depth=depth+1) for r in [(x,m),(m,y)])

def h(k):
    return one if k==0 else 2-Q(k,4)

def triangle(i,j,k):
    return 2*max(i,j,k)<=i+j+k<=14

@lru_cache(None)
def labels():
    # Allow all integer metric patterns, including odd perimeters and repeated classes.
    triples={}
    for i,j,k in product(range(4,8),repeat=3):
        if not triangle(i,j,k):continue
        triples[h(i),h(j),h(k)]=[(u,v,w) for u,v,w in product(range(8),repeat=3)
                      if triangle(i,u,v) and triangle(j,u,w) and triangle(k,v,w)]
    assert len(triples)==10 and all(sum(k)>=Q(5,2) for k in triples)
    print('negative ordered triples',len(triples),'fourth classes',sum(map(len,triples.values())))
    return triples

def angular():
    assert rI-Q(29,100)**2<K and rS-Q(15,100)**2<K
    assert root(1-z)-root(R2)>Q(29,100)
    assert root(Q(3,4)-z)-root(R2)>Q(15,100)
    assert T*(1-root(2*rA))+rA>rS
    assert T*(1-root(2*B))+B<rI
    assert radius(P,Qmax,Qmax)<rA
    def support(x,y,c):
        x,y,c=map(box,(x,y,c))
        w=(x+y-c)/(2*(x*y).sqrt())
        t=(y/(4*B)).sqrt()
        proj=x.sqrt()*(w*t+((1-w*w)*(1-t*t)).sqrt())
        return proj>root(rA) and x+B-2*D*proj<rS
    print('critical companions',prove(support,(one,P),(Y,Qmax),(Y,Qmax)),
          prove(support,(Y,Qmax),(Y,Qmax),(one,P)))
    triples=labels()
    def adjacent(u):
        s=A(T)*(1-root(2*u[0]))+u[0]
        if not s>=u[1]:return False
        for a,b,c in triples:
            angle=acos((s+B-(a-z))/(2*(s*B).sqrt()))
            if not angle+gap(B,B,c-z)+gap(u[1],B,b-z)>3*pi/2:return False
        return True
    def separated(p,s):
        return s[1]<p[0] or gap(p[1],B,K)+gap(s[1],B,K)>gap(p[0],s[0],T)
    print('one support',prove(adjacent,(B,R2)),prove(separated,(B,R2),(B,rI)))
    def cycles(points,distances):
        # point=(index, upper squared radius, right-angle pair index or None)
        costs={}
        for i,(l,r,t) in enumerate(points):
            for j,(m,s,u) in enumerate(points[:i]):
                assert distances[l][m]>=R2
                d=gap(r,s,distances[l][m]-z)
                if t is not None and t==u:d=d.max(pi/2)
                costs[i,j]=costs[j,i]=d
        n=0
        for perm in permutations(range(1,len(points))):
            a=(0,)+perm+(0,)
            assert sum(costs[i,j] for i,j in zip(a,a[1:]))>2*pi
            n+=1
        return n
    count=0
    for (a,d,c),patterns in triples.items():
        tri=[[one,a,d],[a,one,c],[d,c,one]]
        for k in [2,3]:
            pts=[]
            for i in range(3):
                if i<k: pts.extend([(i,R2,i),(i,rI,i)])
                else: pts.append((i,B,None))
            count+=cycles(pts,tri)
        for t in patterns:
            if t[0]!=3:continue
            u=list(map(h,t))
            distances=[row+[w] for row,w in zip(tri,u)]+[u+[one]]
            pts=[(0,rA,None),(3,rS,None),(3,rS,None)]
            pts.extend((j,R2,None) for j in (1,2) if u[j]>=R2)
            assert len(pts)>=4
            count+=cycles(pts,distances)
    print('cyclic orders',count)
    p=(Q(45,100)**2,rI)
    q=(p[0],B)
    assert lower(p,p,Q(1,4))>38*pi/180
    assert lower(p,p,C)>106*pi/180
    assert lower(p,q,C)>125*pi/180
    R=root(R2)
    assert 2*R/3+Q(108,1000)*10/9<2*R*(125*pi/360).cos()
    assert gap(rS,R2,T-z)<125*pi/180
    assert (R-D)<3*R/16
    assert root(rS)<R+(R-root(rA))/3
    assert (46*pi/180).cos()>R2 and Q(113,100)**2<3*R2
    print('local connectivity and relevance checked')

def corners():
    assert b>Q(1,25)
    assert radius(one,Y,Y)>B
    m=radius(T,C,L)
    assert m<K
    # Mixed corners, no fourth competitor in any of the three angular sectors.
    assert 2*gap(m,m,K)/2>gap(Y,Y,T)
    assert (gap(m,m,K)+gap(m,m,Y))/2>gap(one,Y,L)
    assert charge(one,radius(one,Y,Y))<amax and charge(Y)<jmax
    assert gap(C,C,K)>2*jmax+slack
    assert lower((Y,C),(C,Q(2)),K)>Q(1,2)>ordinary_clearance+slack
    assert lower((C,Q(2)),(C,Q(2)),Q(1,4))>slack
    assert phi(C,R2)>Q(1,2)
    assert gap(T,Q(2),Y)>Q(88,100)
    for x,y in [(P,Y),(one,Qmax)]:
        assert 2*(charge(x,radius(x,y,Y))+charge(y)+charge(Y))+slack<pi
    def test(c,transfer):
        def comp(x,y):
            cost=charge(x[0],radius(x[0],y[0],c))+charge(y[0])
            return cost+slack<gap(x[1],y[1],c)+transfer
        return comp
    print('mixed corners',*[prove(test(c,d),(one,T),yrange)
          for yrange,c,d in [((C,Q(2)),Y,0),((Y,C),L,0),((Y,C),C,inc)]])
    # Partial derivatives of area on the enlarged box [1,1.02] x [1.24,1.28]^2.
    low=Q(31,25)
    def area(x,y,c):return root(4*x*y-(x+y-c)**2)/4
    assert min(one+low-Qmax,2*low-P)>16*area(P,Qmax,Qmax)/10
    assert max(P+Qmax-low,2*Qmax-one)<16*area(one,low,low)*Q(21,100)

def blocks():
    assert charge(exception)<Q(1,20)
    assert 2*ordinary_clearance+gap(C,C,2-z)>phi(K)+phi(one-z)
    # Check all signatures for the block width, without relying on angular monotonicity.
    thin=Q(59,100)
    assert 2*phi(Y,R2)<thin+2*ordinary_clearance
    assert phi(Y,R2)+phi(one,R2)<thin+short_clearance+ordinary_clearance
    first=Q(5,18)-z/3
    step=(B-first)/64
    def intrusion(x,a):
        return A(0).max(amax-lower(x,(one,T),a-z))
    def empty(m,n):
        def check(x,y,u):
            return lower(x,u,m-z)+lower(y,u,n-z)>phi(x[0])+phi(y[0])
        return check
    def budget(a,d,c):
        def check(x,y):
            g=lower(x,y,c-z)
            if g>phi(x[0])+phi(y[0]):return True
            free=g-intrusion(x,a)-intrusion(y,d)-(Q(1,10) if a==R2 else 0)
            if not free>slack:return False
            loss=sum(A(0).max(phi(x[0],t)+phi(y[0],t)-g) for t in
                     [first+i*step for i in range(1,65)])
            return step*loss<b*(free-slack)
        return check
    for (a,d,c),patterns in sorted(labels().items()):
        if a>d:continue
        X,U=(a-z,C),(d-z,C)
        assert lower(X,U,c-z)>thin
        for i in (a,d):
            assert lower((i-z,C),(one,T),i-z)>short_clearance
            assert lower((i-z,C),(Y,C),T-i-z)>ordinary_clearance
            assert lower((i-z,C),(Y,C),i-z)>ordinary_clearance
        total=0
        for s,m,n in patterns:
            h0=h(s)
            if not R2<=h0<=T:continue
            top=exception if s==0 and a==R2 else C
            total+=prove(empty(h(m),h(n)),X,U,(h0-z,top))
        print('negative block',a,d,c,'fourth-label rectangles',total,
              'budget rectangles',prove(budget(a,d,c),X,U))

def companion():
    d=Q(1,10**8)
    r=d/10
    b=Q(1,10**12)
    degree=pi/180
    assert (Q(73,2)*degree).cos()>(1+z)/T
    assert (25*degree).tan()<(Q(345,1000)-r)/(Q(708,1000)+r)
    assert (49*degree).tan()>(Q(521,1000)+d+r)/(Q(47,100)-r)
    assert (29*degree).cos()>Q(86,100) and (29*degree).sin()<R2
    assert (2*degree).tan()>Q(13,1000)/D and (49*degree).cos()>Q(65,100)
    cosbound=root(T+b)/(T-4*d)
    basecos=(box((one,one+b))+box((T-b,T+b))-box((T-b,T+b)))/(
        2*(box((one,one+b))*box((T-b,T+b))).sqrt())
    assert abs(basecos-1/root(5))<z
    assert acos(basecos)-acos(cosbound)<pi/4
    apexcos=(2*box((T-b,T+b))-box((one,one+b)))/(2*box((T-b,T+b)))
    u=A(R2).atan()
    assert acos(cosbound)>u-Q(1,10**6)
    assert abs(acos(apexcos)-2*u)<Q(1,10**9)
    print('companion angles checked')

if __name__=='__main__':
    angular()
    corners()
    blocks()
    companion()
    print('all checks passed')
