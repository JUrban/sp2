"""Recheck the strengthened radial comparisons and endpoint coverage."""
from priced import marks,bands,pm
from pathlib import Path
here=Path(__file__).resolve().parent
from counts import *
cases=[(43,1),(44,1),(45,1),(43,2),(44,2),(43,3),(0,3),(0,4)]
scale=10**6

def key(obj):
    m=obj['mark']
    i=next(i for i,(l,h,j,q,r) in enumerate(marks) if m==[str(Q(l,1000)),str(Q(h,1000)),j])
    return i,obj['n'],obj['p']

def readtest(obj):
    k=obj['b']
    assert 0<=k<=16 and obj['radslope']==20000
    *v,s,r,t=(Q(x,10**15) for x in obj['v'])
    C=ranges(k+1,v)
    intercept=c0(C[0])-sum((cost(A[l],C[l]) for l in range(1,k+1)),Q(0))/2
    return C,s,r,t,intercept

def radialtest(obj,n,target):
    C,s,r,t,I=readtest(obj)
    assert obj['mark']==None and len(C)==1 and (n-45)*r>=0
    for j in (0,5,6):
        a,b,k=intervals(j)
        f=dot(C[0],phi[k])-D[k]
        if not j:f-=r+(X-2)/50
        nonnegative(f,a,b)
    val=(I+n*r)*scale
    assert val>target
    print('radial',n,float(val),'slope',float(scale*r),flush=True)
    return val,r*scale

def marked(obj,light43=False):
    C,s,r,t,I=readtest(obj)
    i,n,p=key(obj)
    lo,hi,j,q,_=marks[i]
    light=light43 or (p==1 and n==44 and i<2)
    if light43:assert (i,n,p)==(0,43,2)
    assert obj['m']==p-1 and (n,p) in cases
    assert obj['nearprice']<=q and obj['midprice']<=pm
    if n==43:assert r<=0
    if n==45 or (p==2 and n==44):assert r>=0
    if n==0:assert r>=0 and t>=0
    a,b=Q(lo,1000),Q(hi,1000)
    nonnegative(sum(dot(c,phi[j]) for c in C)-D[j]-s,a,b)
    boxes=0
    split=obj['split']
    assert 1<=split<=100
    for h in (0,1,2,4,5,6):
        if p==1 and h in (1,2,4):continue
        lo,hi,k=intervals(h)
        if h==2:hi=ends[2]
        for j in range(split):
            d,e=lo+(hi-lo)*j/split,lo+(hi-lo)*(j+1)/split
            ps=[dot(c,phi[k]) for c in C]
            ps[0]-=D[k]
            top=alpha(b,e)
            if h==0:
                ps[0]-=r+(X-2)/50
                price=bands(i,light)
            elif h<=4:
                ps[0]-=t
                price=[(-1,Q(3,10),0),(Q(3,10),Q(62,100),pm)]
            else:price=[(-1,top,0)]
            last=-1
            for u,w,y in price:
                assert u==last and w>u
                last=w
                if u>=top:continue
                fs=[ps[0]+Q(y*p,scale)]+ps[1:]
                boxes+=positive_rows(fs,G[:len(C)],d,e,u,min(w,top))
            assert last>=top
    val=(I+s+n*r+(p-1)*t)*scale
    print('marked',i,n,p,'gain',float(val),'boxes',boxes,flush=True)
    return val,r*scale,t*scale

def verify():
    raw=(here/'marked.json').read_bytes()
    print('marked data',sha256(raw).hexdigest())
    data=json.loads(raw)
    assert len(data)==4+len(marks)*len(cases)
    radial={}
    for obj,n,target in zip(data[:3],[44,45,46],[3068,190,2951]):
        val,r=radialtest(obj,n,target)
        if n==44:assert val-r>6400
        radial[n]=val
    pair=marked(data[3],True)
    tangents={key(obj):marked(obj) for obj in data[4:]}
    assert all((i,n,p) in tangents for i in range(len(marks)) for n,p in cases)
    return radial,pair,tangents
if __name__=='__main__':verify()
