"""Independent degree-12 enclosures of the joint angular inequality."""
from angular6 import *
from flint import fmpz_mat as IM
from collections import Counter

def read(path):
    raw=path.read_bytes()
    print('joint witness',path.name,sha256(raw).hexdigest(),flush=True)
    data=json.loads(raw)
    scale=data['scale']
    assert scale>0 and data['n']==79 and Q(data['w'])==1
    mats=[read_matrix(m)/scale for m in data['F']]
    g=[Q(t,scale) for t in data['g']]
    r=Q(data['r'],scale)
    assert len(g)==14 and min(g)>=0 and len(mats)<=13
    for i,m in enumerate(mats):
        check_pd(m,len(mats)-i)
    T=[sum(comb(j,2*k)*X**(j-2*k)*(X**2-1)**k for k in range(j//2+1))
       for j in range(len(mats))]
    W=symmetric_power([mats],T)
    a=repeated(W)
    h=a(1)/6+sum(g)/2
    a+=r+sum(v*p for v,p in zip(g,G[1:]))
    F=M(169,13)
    for i,j,k in product(range(W.ncols()),repeat=3):
        F[13*i+j,k]=W[W.ncols()*i+j,k]
    return F,a,h,r

S=2**28
nodes=[Q(k,64) for k in (0,1,4,9,16,24,32,40,48,55,60,63,64)]
ip=M([[z**i for i in range(13)] for z in nodes]).inv()
def prices(a,degree):
    rows=[]
    def add(l,r,q):
        p=((a-q)/77)(l+(r-l)*X)
        v=P((ip*M([[p(i)] for i in nodes])).entries())
        diff=p-v
        e=max(max(bern(diff,Q(i,16),Q(i+1,16),max(0,diff.degree()))) for i in range(16))
        if e>Q(1,10**7):
            assert r-l>Q(1,100)
            m=(l+r)/2
            add(l,m,q)
            add(m,r,q)
            return
        y=np.array([int((t*S).ceil()) for t in bern(v+e,0,1,12)],dtype=np.int64)
        T=tensor([X**k for k in range(13)],l,r,12).numer_denom()
        rows.append(((l,r),y,T))
    for l,r,q in charges:
        if degree==10 and l==c(30): q=P([40])
        add(l,r,q)
    return rows

def project(data,transform):
    W,d=data
    T,m=transform
    return (T*IM(13,169,W.entries())).transpose(),d*m

def dyadic(data):
    W,d=data
    return np.array([int(-((-x*S)//d)) for x in W.entries()],dtype=np.int64).reshape((13,)*3)

def check(path,eps,floor):
    W,a,h,r=read(path)
    gain=comb(79,2)*r-79*h-comb(79,3)*eps
    print('joint gain',float(gain),flush=True)
    assert gain>floor
    blocks=prices(a,10 if path.name=='fused.json' else 11)
    print('joint intervals',[r for (l,r),y,T in blocks],flush=True)
    seen=Counter()
    # Null intersection by weighted Cauchy-Schwarz, with weights (7,7,3).
    assert 17**2>R2*(98*(1+c(22))+9+84*c(51))
    assert 9>R2*(3+2*c(119))
    def visit(P,H,b,depth=0):
        seen['nodes']+=1
        z=eps+(c(31) if b[0][0]>=c(49) else 0)
        if int(P.max())<=z*S:
            seen['direct']+=1
            return
        if b[0][1]<=c(22) or sum(t for _,t in b)<=c(119):
            if int(H.max())<=z*S:
                seen['zero']+=1
                return
        if excluded(b):
            seen['empty']+=1
            return
        assert depth<99,(b,float(Q(int(P.max()),S)),float(Q(int(H.max()),S)))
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
    roots(0,W.numer_denom(),(W+li(0)*10**6).numer_denom(),(),())
    print('joint traversal',seen,flush=True)

def verify():
    check(witness/'fused.json',Q(17,100000),Q(245572,100))

if __name__=='__main__':
    verify()
