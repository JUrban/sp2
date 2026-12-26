"""Directed radius-box proof for the ordinary disk of radius 1/2."""
from flint import fmpq as Q, arb as A,ctx
from itertools import permutations, product, combinations
from functools import lru_cache

ctx.prec=100
K=4096
Z=Q(0); O=Q(1); H=Q(1,2); S=Q(1,5)
pi=A.pi()
P=pi.upper().fmpq()
PLOW=pi.lower().fmpq()
TURN=2*P
LIMIT=(pi/4-H).lower().fmpq()
OPENING=Z

@lru_cache(None)
def cost(i):
    x=Q(i,K)
    return ((A(x).acos()-x*A(1-x*x).sqrt())/4).upper().fmpq()

@lru_cache(None)
def data(i):
    x=Q(i,K)
    v=x*x-Q(1,4)
    if v<=Q(2,9):
        e=((5-A(25-28*v).sqrt())/2).upper().fmpq()
    elif v<H*H:
        e=(H-A(H*H-v).sqrt()).upper().fmpq()
    else:e=2*v
    if v<=H*H:
        w=(H-A(H*H-v).sqrt()).upper().fmpq()
    else:
        n=int(2*e)
        w=A(Q(n,4)+(e-n*H)**2).sqrt().upper().fmpq()
    return x,e,w

def angle(x,y,h):
    if h>(x+y)**2:return TURN
    c=(x*x+y*y-h)/(2*x*y)
    if c>=1:return Z
    if c<=-1:return pi.lower().fmpq()
    return A(c).acos().lower().fmpq()

@lru_cache(120000)
def gap(i,j,off,same=False,nearest=True):
    x,u,w=data(i)
    y,v,z=data(j)
    m=u+v
    if off==2:return angle(x,y,min(O,Q(5,2)-x*x-y*y))
    if off==1 and m<2:h=1+(2-m)/4
    elif not nearest and m<=2:h=O
    elif m<S:h=Q(6,5)
    elif m<=2:h=1+min(S*(2-S),m*(2-m))/7
    else:h=2-m/2
    if same:h=max(h,2-(w+z)**2)
    assert h>=abs(x*x-y*y)
    return angle(x,y,h)

@lru_cache(60000)
def odd(i,j,omega):
    x,u,_=data(i)
    y,v,_=data(j)
    m=u+v
    if not 0<m<2:return Q(2)
    cos=-O if omega>=PLOW else A(omega).cos().lower().fmpq()
    c=max(O,x*x+y*y-2*x*y*cos)
    if c>=2:return Q(2)
    if c>=2-m/2:
        r=1-(2-m)*(2-c)/m
    else:
        z=(c-1)/(2-m)
        r=min(m*z,7*z*z)
    return A(r).sqrt().upper().fmpq()

@lru_cache(None)
def tours(n):
    return [(0,)+s+(0,) for s in permutations(range(1,n)) if s[0]<s[-1]]

def close(r,A,n,F):
    x=[data(i)[0] for i in r]
    for step in range(10):
        W=[[O]*n for _ in r]
        for j,i in combinations(range(n),2):
            omega=TURN-max(A[i][k]+A[j][k]for k in range(n)if k!=i and k!=j)
            if omega<A[i][j]:return True
            if F[i] and F[j]:W[i][j]=W[j][i]=Q(2)
            else:W[i][j]=W[j][i]=odd(r[j],r[i],omega)
        changed=False
        for j,i in combinations(range(n),2):
            if F[i] and F[j]:continue
            d=2-min(W[i][k]+W[k][j] for k in range(n) if k!=i and k!=j)**2
            if d<1:continue
            b=angle(x[i],x[j],d)
            if b>A[i][j]+Q(1,10**7):
                A[i][j]=A[j][i]=b
                changed=True
        if not changed:break
    return False

def ordered(r,A,tour,F,start=None,end=None):
    n=len(r)
    x=[data(i)[0] for i in r]
    order=[tour.index(i) for i in range(n)]
    B=[row[:] for row in A]
    if start is not None:B[start][end]=max(B[start][end],OPENING)
    through=[(i,j,k, Z if (order[k]-order[i])%n < (order[j]-order[i])%n else TURN)
             for k,i,j in permutations(range(n),3)]
    for step in range(10):
        for i,j,k,t in through:
            B[i][j]=max(B[i][j],B[i][k]+B[k][j]-t)
        W=[[O]*n for _ in r]
        for j,i in combinations(range(n),2):
            if B[i][j]+B[j][i]>TURN:return True
            omega=TURN-max(B[i][j],B[j][i])
            if F[i] and F[j]:W[i][j]=W[j][i]=Q(2)
            else:W[i][j]=W[j][i]=odd(r[j],r[i],omega)
        changed=False
        for j,i in combinations(range(n),2):
            if F[i] and F[j]:continue
            d=2-min(W[i][k]+W[k][j] for k in range(n) if k!=i and k!=j)**2
            if d<1:continue
            b=angle(x[i],x[j],d)
            if b>min(B[i][j],B[j][i])+Q(1,10**7):
                B[i][j]=max(B[i][j],b)
                B[j][i]=max(B[j][i],b)
                changed=True
        if not changed:break
    return False

def ordered_exclusion(r,A,n,F):
    if n>4:return False
    if OPENING:
        return all(sum(A[i][j] for i,j in zip(ts,ts[1:]))-A[a][b]>TURN-OPENING
                   or ordered(r,A,ts,F,a,b)
                   for ts in tours(n) for a,b in zip(ts,ts[1:]))
    return all(sum(A[i][j] for i,j in zip(ts,ts[1:]))>TURN or ordered(r,A,ts,F)
               for ts in tours(n))

def no_cycle(A,n):
    if OPENING and all(sum(A[i][j] for i,j in zip(ts,ts[1:]))-
                       max(A[i][j]for i,j in zip(ts,ts[1:]))>TURN-OPENING
                       for ts in tours(n)):return True
    if sum(sum(sorted(A[i][:i]+A[i][i+1:])[:2])for i in range(n))>2*TURN:return True
    return all(sum(A[i][j] for i,j in zip(ts,ts[1:]))>TURN for ts in tours(n))

def exclude_assignment(r,F):
    n=len(r)
    near=not OPENING or 2*r[0]**2<K**2
    A=[[gap(min(i,j),max(i,j),F[a]+F[b],False,min(a,b)==0 and near)for a,i in enumerate(r)]for b,j in enumerate(r)]
    if any(A[i][j]>P for j,i in combinations(range(n),2)):return True
    if n==2:return False
    if no_cycle(A,n):return True
    if n>4:return False
    if close(r,A,n,F):return True
    if no_cycle(A,n):return True
    if ordered_exclusion(r,A,n,F):return True
    for seq in product((0,1),repeat=n-1):
        signs=(0,)+seq
        C=[x[:] for x in A]
        for j,i in combinations(range(n),2):
            if signs[i]==signs[j]:
                C[i][j]=C[j][i]=max(C[i][j],gap(r[j],r[i],F[i]+F[j],True,j==0 and near))
        if any(C[i][j]>P for j,i in combinations(range(n),2)):continue
        if no_cycle(C,n):continue
        if close(r,C,n,F):continue
        if not ordered_exclusion(r,C,n,F):return False
    return True

def exclude(r):
    n=len(r)
    if n>=5:
        relaxed=[[gap(i,j,2)for i in r]for j in r]
        if no_cycle(relaxed,n):return True
    f=max(0 if OPENING else 1,sum(2*i*i<K*K for i in r))
    for seq in product((0,1),repeat=n-f):
        if not exclude_assignment(r,(0,)*f+seq):return False
    return True

def check(l,u,depth=0):
    if sum(map(cost,l))<=LIMIT:return 1,depth
    if not OPENING and 2*l[0]*l[0]>=K*K:return 1,depth
    if exclude(u):return 1,depth
    k=max(range(len(l)),key=lambda j:(u[j]-l[j])**2*(K-l[j]))
    b=(u[k]+l[k])//2
    assert b>l[k],(l,u)
    v=u[:];v[:k+1]=[min(c,b) for c in v[:k+1]]
    a,h=check(l,v,depth+1)
    v=l[:];v[k:]=[max(c,b)for c in v[k:]]
    e,f=check(v,u,depth+1)
    return a+e,max(h,f)

if __name__=="__main__":
    assert __debug__
    assert 9*angle(O,O,H)>TURN
    assert 2*cost(K//2)>LIMIT and cost(K//2)<LIMIT
    for n in range(2,9):
        print("neighbors",n,"terminal boxes and depth",check([K//2]*n,[K]*n))
    OPENING=Q(3)
    LIMIT-=Q(1,100)
    assert 5*angle(O,O,H)+OPENING>TURN
    for n in range(2,6):
        print("opening",OPENING,"neighbors",n,"terminal boxes and depth",check([K//2]*n,[K]*n))
    # Interface estimates in gluing.md.
    lo=Q(121,100)
    hi=Q(129,100)
    assert A((1+hi-lo)/2).upper()<A(lo).sqrt()*A(Q(105,100)).cos()
    assert A(1-O/(2*hi)).acos()>Q(9,10)
    assert A(1-Q(113,100)/(2*lo)).acos()<Q(11,10)
    assert A(1-O/(8*hi)).acos()>Q(44,100)
    assert TURN<Q(44,100)*15 and TURN-angle(O,O,H)-OPENING<Q(44,100)*6
    g=A(Q(96,100)).sqrt()
    assert (g.acos()-g/5)/4<Q(14,10000)
    assert cost(K//2)+Q(14*14,10000)<LIMIT
