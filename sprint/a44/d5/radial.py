"""Exact radial and marked tests, with joint near and middle counts."""
from charges import marks,pm
from counts import *
here=Path(__file__).resolve().parent
scale=10**6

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

def marked(obj,i,n,p,target):
    C,s,r,t,I=readtest(obj)
    lo,hi,j,q,_=marks[i]
    a,b=Q(lo,1000),Q(hi,1000)
    assert obj['mark']==[str(a),str(b),j] and obj['n']==n and obj['p']==p and obj['m']==p-1
    assert obj['nearprice']==q and obj['midprice']==pm
    if n==43:assert r<=0
    if n==45 or (p==2 and n==44):assert r>=0
    if p==3:assert r>=0 and t>=0
    nonnegative(sum(dot(c,phi[j]) for c in C)-D[j]-s,a,b)
    boxes=0
    split=4 if (p==1 and ((n==44 and i in (0,1)) or (n==45 and i in (3,5)))) else 3
    for h in (0,1,2,4,5,6):
        if p==1 and h in range(1,5):continue
        lo,hi,k=intervals(h)
        if h==2:hi=ends[2]
        for j in range(split):
            d,e=lo+(hi-lo)*j/split,lo+(hi-lo)*(j+1)/split
            ps=[dot(c,phi[k]) for c in C]
            ps[0]-=D[k]
            top=alpha(b,e)
            if h==0:
                ps[0]-=r+(X-2)/50
                bands=[(-1,Q(1,10),0),(Q(1,10),top,q)]
                if hi<=2060:bands=[(-1,Q(-1,5),25),(Q(-1,5),Q(1,10),0),bands[1]]
            elif h<=4:
                ps[0]-=t
                bands=[(-1,Q(3,10),0),(Q(3,10),top,pm)]
            else:
                bands=[(-1,top,0)]
            for u,w,y in bands:
                fs=[ps[0]+Q(y*p,scale)]+ps[1:]
                boxes+=positive_rows(fs,G[:len(C)],d,e,u,w)
    val=(I+s+n*r+(p-1)*t)*scale
    assert val>target,(i,n,p,float(val))
    print('marked',i,n,p,'gain',float(val),'boxes',boxes,flush=True)
    return val

def verify():
    raw=(here/'radial.json').read_bytes()
    print('radial data',sha256(raw).hexdigest())
    data=json.loads(raw)
    assert len(data)==3+len(marks)*6
    for obj,n,target in zip(data[:3],[44,45,46],[3068,190,2951]):
        val,r=radialtest(obj,n,target)
        if n==44:assert val-r>6400
    rows=[(43,1,5000),(44,1,2437),(45,1,2159),(43,2,3798),(44,2,3193),(0,3,4041)]
    for i,mark in enumerate(marks):
        for j,(n,p,target) in enumerate(rows):
            marked(data[3+6*i+j],i,n,p,target)
if __name__=='__main__':verify()
