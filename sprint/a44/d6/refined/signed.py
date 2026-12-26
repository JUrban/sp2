"""Reweight a45 and Li angular matrices by rational factors."""
import sys
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent))
from joint import *

def layers():
    raw=(witness/'joint11.json').read_bytes()
    assert sha256(raw).hexdigest()=='e13acd648066797b198b6957724ba394e08bc0bebf91c344d71d4ab96c09d153'
    data=json.loads(raw)
    mats=[read_matrix(m)/data['scale'] for m in data['F']]
    assert len(mats)==12
    T=[sum(comb(j,2*k)*X**(j-2*k)*(X**2-1)**k for k in range(j//2+1)) for j in range(13)]
    # Convert all bases to Chebyshev coordinates through degree 12-i.
    lists=[]
    for layer,basis,d in [(mats,T,1)]+[(s,L,10**6) for s in B]:
        target=[]
        for i,m in enumerate(layer):
            check_pd(m,len(layer)-i)
            V=M([[T[j][h] for j in range(13-i)] for h in range(13-i)]).inv()
            V=V*M([[p[h] for p in basis[:len(layer)-i]] for h in range(13-i)])
            target.append(d*V*m*V.transpose())
        lists.append(target)
    return T,lists

def compose(path,borrow):
    raw=path.read_bytes()
    print('angular coefficients',path.name,sha256(raw).hexdigest())
    scale=10**12
    w=[Q(v,scale) for v in json.loads(raw)]
    assert len(w)==78+91+45+7+15 and borrow in (0,1,2)
    T,lists=layers()
    blocks=[M(13-i,13-i) for i in range(13)]
    it=iter(w[:-15])
    for j,layer in enumerate(lists):
        for i,m in enumerate(layer):
            if j==3:
                factor=next(it)
                assert factor>=0
                blocks[i]+=factor*m
                continue
            # Split the nonzero principal block into rational rank-one terms.
            for k in range(len(layer)-i):
                assert m[k,k]>0
                col=M([[m[r,k]] for r in range(13-i)])
                term=col*col.transpose()/m[k,k]
                factor=next(it)
                assert factor>=(-1 if 1<=j<=borrow else 0)
                blocks[i]+=factor*term
                m=m-term
            assert not any(m.entries())
    assert not list(it)
    # Round entries with diagonal compensation. Check full positivity again.
    for i,m in enumerate(blocks):
        v=M([[Q(int((m[s,t]*scale).floor())+int(s==t)*(14-i),scale) for t in range(13-i)] for s in range(13-i)])
        blocks[i]=v
        for layer in lists[1:borrow+1]:
            if i<len(layer):v=v+layer[i]
        check_pd(v,13-i)
    g,r=w[-15:-1],w[-1]
    assert len(g)==14 and min(g)>=0
    W=symmetric_power([blocks],T)
    a=repeated(W)
    h=a(1)/6+sum(g)/2
    a+=r+sum(v*p for v,p in zip(g,G[1:]))
    return W,a,h,r

def prices(a,n):
    rows=[]
    def add(l,r,q):
        # Degree-12 interpolation plus a one-sided residual on 16 subintervals.
        p=((a-q)/(n-2))(l+(r-l)*X)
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
        if l==Q(-1):q=P([51])
        if l==c(-91):q=P([c(440)])
        add(l,r,q)
    return rows

def check(path,eps,floor,n,borrow):
    W,a,h,r=compose(path,borrow)
    gain=comb(n,2)*r-n*h-comb(n,3)*eps
    print('joint gain',float(gain),flush=True)
    assert gain>floor
    blocks=prices(a,n)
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
    # Each sorted product uses both W and W with Li on the zero-overlap domain.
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
    return gain
