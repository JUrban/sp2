"""Joint three-point certificates on 79 near directions."""
from angular import *
from itertools import combinations_with_replacement
def truncate(f,a,b,n=12):
    mid=(a+b)/2
    rad=(b-a)/2
    p=f(mid+rad*X)
    T=chebyshev(p.degree())
    err=Q(0)
    while p.degree()>n:
        i=p.degree()
        v=p[i]/T[i][i]
        err+=abs(v)
        p-=v*T[i]
    return p((X-mid)/rad)+err

def check(stronger=False):
    path=here/("joint11.json" if stronger else "fused.json")
    eps=Q(23 if stronger else 18,100000)
    params,T,P,c,r=read(path)
    assert params['n']==79 and Q(params['w'])==1
    assert len(params['F'])==(12 if stronger else 11) and len(params['g'])==14
    n=79
    val=comb(n,2)*r-c*n-comb(n,3)*eps
    assert val>(2557 if stronger else 2454)
    print('joint angular',float(val))
    assert Q(24,10)**2>R2*(Q(244,100)+Q(16,100)+Q(16,10)*Q(51,100))
    S=10**8
    seen=0
    z0=int((eps*S).floor())
    def rec(box,U,H,k):
        nonlocal seen
        seen+=1
        if box[0][0]>box[1][1] or box[1][0]>box[2][1]:return
        if U.max()<=z0:return
        if H.max()<=z0 and (box[0][1]<=Q(22,100) or sum(b for a,b in box)<=Q(119,100)):return
        if sum(b for a,b in box)<-Q(3,2):return
        if 1+2*max(x*y*z for x in box[0] for y in box[1] for z in box[2])<sum(max(a,-b,0)**2 for a,b in box):return
        assert k>0,(box,U.max()/S,H.max()/S)
        d=max(range(3),key=lambda j:box[j][1]-box[j][0])
        a,b=box[d]
        m=(a+b)/2
        for sub,V,Z in zip([(a,m),(m,b)],split(U,d),split(H,d)):
            rec(box[:d]+(sub,)+box[d+1:],V,Z,k-1)
    cuts=[Q(x,100) for x in [-100,-91,-87,-40,22,25,30,49,50,51]]
    charges=[50,4,0,0,5,18,40,4000*(Q(1,2)-X),1000*(X-Q(1,2))]
    if stronger:
        cuts=[Q(x,100) for x in [-100,-91,-87,-50,-15,22,25,30,49,50,51]]
        charges=[50,4,0,0,0,5,18,45,4000*(Q(1,2)-X),1000*(X-Q(1,2))]
    offsets=[truncate((P-g)/77,a,b) for a,b,g in zip(cuts,cuts[1:],charges)]
    l=li()
    base=add(T,l-l)
    for i,j,k in combinations_with_replacement(range(len(offsets)),3):
        box=tuple((cuts[t],cuts[t+1]) for t in (i,j,k))
        V=base.copy()
        for d,t in enumerate([i,j,k]):
            for h in range(13):
                V.swapaxes(0,d)[h,0,0]+=offsets[t][h]
        if cuts[i]>=Q(49,100):V[0,0,0]-=Q(31,100)
        U=ceil(bern_exact(V,box),S)
        H=ceil(bern_exact(V+l,box),S)
        rec(box,U,H,60)
    print('joint angular boxes',seen)

if __name__=='__main__':check()
