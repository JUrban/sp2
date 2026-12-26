"""Exact Chebyshev and harmonic polynomial comparisons for near directions."""
import sys
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent))
from triplepoly import *
from flint import fmpz_mat as IM
from collections import Counter
import triplevolume
from cliques import t

def symmetric_power(layers,basis):
    # Rows flatten (first,second) argument, with powers along all three axes.
    n=14
    N=n+1
    coeffs=M(N*N,N)
    for layer in layers:
        for l,m in enumerate(layer):
            f=harmonic(4,l)
            for p in range(l//2+1):
                s=l-2*p
                for a in range(s+1):
                    proj=(1-X**2)**p*X**a
                    v=[proj*b for b in basis[:len(layer)-l]]
                    assert all(p.degree()<=n for p in v)
                    v=M([[p[i] for p in v] for i in range(N)])
                    slab=v*m*v.transpose()
                    h=f[s]*comb(s,a)*(-1)**a
                    for i,x in enumerate(slab.entries()):
                        coeffs[i,s-a]+=h*x
    val=M(N*N,N)
    for a,b,d in product(range(N),repeat=3):
        assert coeffs[N*a+b,d]==coeffs[N*b+a,d]
        val[N*a+b,d]=(coeffs[N*a+b,d]+coeffs[N*a+d,b]+coeffs[N*b+d,a])/3
    return val

@cache
def li_poly():
    return symmetric_power(B,L)*10**6

def repeated(T):
    n=T.ncols()
    return sum(T[i*n+j,k]*X**(j+k) for i,j,k in product(range(n),repeat=3))

def transform(power,box):
    N=power.ncols()
    for a,b in box:
        V=tensor([X**k for k in range(N)],a,b,N-1)
        power=(V*M(N,N*N,power.entries())).transpose()
    return np.array(power.entries(),dtype=object).reshape((N,N,N))

def regular():
    half=Q(1,2)
    angles=(half,)*3
    norms=(Q(2),)*3
    regular=triplevolume.hermite_bound(angles,norms,6)*10**6
    pre=triplevolume.simple_bound(angles,norms)[2][-1]*10**6
    assert pre<arb(t(241251)) and regular<arb(t(198346))
    V=transform(li_poly(),[(half,half)]*3)
    val=V[0,0,0]
    assert val<-t(198523)
    T=transform(li_poly(),[(t(490),t(510))]*3)
    for k in range(3):
        der=max(map(abs,np.diff(T,axis=k).ravel()))*14/t(20)
        assert der<515
    print('regular upper',regular,'Li polynomial',float(val),'derivative',float(der),flush=True)
    Z=t(55)
    hinv=Q(5,2)
    abs_xi=t(35)
    contraction=1-hinv*t(20)
    assert Q(325,10000)/contraction<abs_xi
    assert 2/contraction<t(2106)
    assert 2*hinv/contraction<t(5270)
    assert 2/(1-2*abs_xi)**2<t(2313)
    assert 2*abs_xi+t(2313)*abs_xi*t(5270)<t(500)
    assert 2*t(20)/t(480)<t(100)
    assert Q(4)/t(380)-t(500)-t(600)>t(9420)
    assert 2*t(2106)/(1-2*abs_xi)<t(4530)
    assert 2+4*t(4530)<t(20200)
    assert Q(6,5)*(half+t(20200)*t(190))<t(5206)
    R=t(198346)
    assert t(9420)-t(241251)*t(5206)/R>t(3080) and t(3080)*R/(1+t(3080)*Z)>515
    assert val+R<-t(177)

def read(path,n,borrow):
    raw=path.read_bytes()
    print('joint witness',path.name,sha256(raw).hexdigest(),flush=True)
    data=json.loads(raw)
    scale=data['scale']
    assert scale>0 and data['n']==n and data['borrow']==borrow and borrow in (0,1,2)
    mats=[read_matrix(m)/scale for m in data['F']]
    g=[Q(t,scale) for t in data['g']]
    r=Q(data['r'],scale)
    assert len(g)==16 and min(g)>=0 and len(mats)==15
    T=[sum(comb(j,2*k)*X**(j-2*k)*(X**2-1)**k for k in range(j//2+1))
       for j in range(len(mats))]
    for i,m in enumerate(mats):
        q=15-i
        if borrow:
            V=M([[T[j][h] for j in range(q)] for h in range(q)])
            for j in range(borrow):
                if i<len(B[j]):
                    R=V.inv()*M([[p[h] for p in L[:len(B[j])-i]] for h in range(q)])
                    m=m+R*B[j][i]*R.transpose()*10**6
        check_pd(m,q)
    W=symmetric_power([mats],T)
    a=repeated(W)
    h=a(1)/6+sum(g)/2
    a+=r+sum(v*p for v,p in zip(g,G[1:]))
    return W,a,h,r

from charges import charges

S=2**28
nodes=[Q(k,64) for k in (0,1,3,7,12,18,25,32,39,46,52,57,61,63,64)]
ip=M([[z**i for i in range(15)] for z in nodes]).inv()
def prices(a,n,wide):
    rows=[]
    def add(l,r,q):
        p=((a-q)/(n-2))(l+(r-l)*X)
        v=P((ip*M([[p(i)] for i in nodes])).entries())
        diff=p-v
        e=max(max(bern(diff,Q(i,16),Q(i+1,16),max(0,diff.degree()))) for i in range(16))
        if e>Q(1,10**6) or any(l<t(k)<r for k in [220]):
            assert r-l>Q(1,1000)
            m=t(220) if l<t(220)<r else (l+r)/2
            add(l,m,q)
            add(m,r,q)
            return
        y=np.array([int((t*S).ceil()) for t in bern(v+e,0,1,14)],dtype=np.int64)
        T=tensor([X**k for k in range(15)],l,r,14).numer_denom()
        rows.append(((l,r),y,T))
    for l,r,q in charges:add(l,t(510) if wide and r==t(505) else r,q)
    return rows

def project(data,transform):
    W,d=data
    T,m=transform
    return (T*IM(15,225,W.entries())).transpose(),d*m

def dyadic(data):
    W,d=data
    return np.array([int(-((-x*S)//d)) for x in W.entries()],dtype=np.int64).reshape((15,)*3)

def check(path,n,borrow,eps,floor,wide=False):
    W,a,h,r=read(path,n,borrow)
    gain=comb(n,2)*r-n*h-comb(n,3)*eps
    print('joint gain',float(gain),flush=True)
    assert gain>floor
    blocks=prices(a,n,wide)
    print('joint intervals',[r for (l,r),y,T in blocks],flush=True)
    seen=Counter()
    # Null intersection by weighted Cauchy-Schwarz, with weights (5,5,2).
    assert 12**2>radius**2*(50*(1+t(224))+4+40*t(500))
    assert 60>5*radius**2 and 24>10*radius**2
    assert 9>radius**2*(3+2*t(1160))
    def visit(P,H,b,depth=0):
        seen['nodes']+=1
        z=eps+(t(150) if b[0][0]>=t(490) else 0)
        if int(P.max())<=z*S:
            seen['direct']+=1
            return
        if b[0][1]<=t(224) or sum(t for _,t in b)<=t(1160):
            if int(H.max())<=z*S:
                seen['zero']+=1
                return
        if excluded(b):
            seen['empty']+=1
            return
        assert depth<90,([float((l+r)/2) for l,r in b],float(Q(int(P.max()),S)),float(Q(int(H.max()),S)))
        axis=max(range(3),key=lambda j:b[j][1]-b[j][0])
        l,r=b[axis]
        m=(l+r)/2
        for A,B,I in zip(split(P,axis),split(H,axis),[(l,m),(m,r)]):
            visit(A,B,b[:axis]+(I,)+b[axis+1:],depth+1)
    def roots(I,p,h,b,ys):
        if len(ys)<3:
            for j in range(I,len(blocks)):
                v,y,T=blocks[j]
                roots(j,project(p,T),project(h,T),b+(v,),ys+(y,))
            return
        seen['roots']+=1
        P,H=dyadic(p),dyadic(h)
        assert all(int(x.max())<2**59 and int(x.min())>-2**59 for x in (*ys,P,H))
        extra=ys[0][:,None,None]+ys[1][None,:,None]+ys[2][None,None,:]
        visit(P+extra,H+extra,b)
    roots(0,W.numer_denom(),(W+li_poly()).numer_denom(),(),())
    print('joint traversal',seen,flush=True)
    return gain
