"""Larger marked prices, including a reserve for a single close middle mark."""
from charges import *
from paircheck import verify_box,near,middle,alpha,ends,combinations_with_replacement,nonnegative
marks=[(2010,2020,0,89,70),(2020,2030,0,112,90),(2030,2060,0,165,145),
       (2060,2140,0,120,120),(2140,2180,1,190,190),(2180,2220,1,160,160),
       (2220,2250,1,145,145),(2250,2280,2,120,120)]
pm=120
def bands(i,light=False):
    a,b,j,p,r=marks[i]
    if b<=2060:
        l=[(-1000,-820,80),(-820,-580,30),(-580,-300,55),(-300,-200,25),(-200,0,5),(0,100,20)]
        if light:
            assert i<2
            l[0]=(-1000,-820,60)
            l.extend([(100,495,p),(495,580,40 if i==0 else 30)])
        else:l.append((100,580,p))
    else:
        l=[(-1000,-820,80),(-820,50,0),(50,580,p)]
    return [(t(a),t(b),q) for a,b,q in l]
def verify():
    N=(Q(2),near)
    assert charges[0][0]==-1 and charges[-1][1]==t(505)
    assert all(a<b and b==c for (a,b,_),(c,_,_) in zip(charges,charges[1:]))
    assert alpha(near,near)<t(505) and alpha(near,middle)<t(580)
    assert alpha(middle,middle)<t(620)
    assert alpha(2,near,middle)>t(340) and alpha(2,2,middle)>t(350)
    assert alpha(2,near,near)>t(490) and alpha(t(2020),t(2020))<t(510)
    assert t(marks[0][0])==near and t(marks[-1][1])==middle
    assert all(d[1]==e[0] for d,e in zip(marks,marks[1:]))
    assert all(ends[j]<=t(a)<t(b)<=ends[j+1] and 0<r<=p for a,b,j,p,r in marks)
    points=sorted(set([edge]+[r for _,r,_ in charges]+[Q(-1)]))
    total=0
    for a,b in zip(points,points[1:]):
        q=next(q for s0,s1,q in charges if s0<=a<b<=s1)
        extras=W if s<=a<edge else 3000*(t(500)-X) if edge<=a<t(500) else P()
        f=q+extras
        if f:
            nonnegative(f,a,b)
            total+=verify_box((N,N,(a,b)),0,0,f/10**6,Q(2))
    # Verify the upper prices used when including a mark in the angular set.
    for a,b,q in charges:
        cap=20 if b<=t(-870) else 0 if b<=t(255) else 5 if b<=t(280) else 35 if b<=t(380) else 110 if b<=t(495) else 25 if b<=t(500) else 30
        if cap-q:nonnegative(cap-q,a,b)
    for i,(l,h,j,p,r) in enumerate(marks):
        lo,hi=t(l),t(h)
        for a,b in zip(points,points[1:]):
            q=next(q for s0,s1,q in charges if s0<=a<b<=s1)
            extras=W if s<=a<edge else 3000*(t(500)-X) if edge<=a<t(500) else P()
            f=q+extras+2*r
            u=max(a,alpha(2,2,hi))
            v=min(b,alpha(near,near,lo))
            if u>=v:continue
            total+=verify_box((N,N,(u,v)),0,0,f/10**6,lo,hi)
        D=(lo,hi)
        if p>r:
            total+=verify_box((N,D,(t(490),t(580))),0,j,P([Q(p-r,10**6)]),Q(2),near)
        for u,w,y in bands(i):
            if not y:continue
            if w<=t(100):total+=verify_box((N,D,(u,w)),0,j,P([Q(y,10**6)]))
            else:
                assert y==p
                total+=verify_box((N,D,(u,w)),0,j,P([Q(p,10**6)]),near)
        # A low middle side absorbs more of the middle-middle charge
        # when the other one is long.
        if h<=2060:
            total+=verify_box((N,D,(t(340),t(580))),0,j,P([Q(2*p+pm,2*10**6)]),near,middle)
            total+=verify_box((N,D,(t(340),t(580))),0,j,P([Q(p+pm,10**6)]),t(2140),middle)
        elif l>=2140:
            total+=verify_box((N,D,(t(340),t(580))),0,j,P([Q(2*p+pm,2*10**6)]),t(2060),middle)
        else:
            total+=verify_box((N,D,(t(340),t(580))),0,j,P([Q(2*p+pm,2*10**6)]),near,middle)
        if i<2:
            assert alpha(2,lo,near)>t(495)
            top=t(510 if i==1 else 507)+Q(1,2000)*(i==0)
            assert alpha(near,hi)<top
            assert 6000*(top-t(500))<=p-(30 if i==1 else 40)
            for x,z,y in [(255,280,5),(280,380,35),(380,495,110)]:
                total+=verify_box((N,D,(t(x),t(z))),0,j,P([Q(2*(p+y)+2*pm,2*10**6)]))
        print('middle prices',i,total,flush=True)
    Ds=[(near,ends[1]),(ends[1],ends[2]),(ends[2],middle)]
    for (j,d),(k,e) in combinations_with_replacement(enumerate(Ds),2):
        total+=verify_box((d,e,(t(300),t(620))),j,k,P([Q(pm,10**6)]),near)
    print('revised prices',total,flush=True)
if __name__=='__main__':verify()
