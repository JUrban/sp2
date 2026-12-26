"""Full price verification in dimension five."""
from charges import *
from paircheck import verify_box,all_stats,near,middle,alpha,ends,combinations_with_replacement
def verify():
    N=(Q(2),near)
    assert charges[0][0]==-1 and charges[-1][1]==t(505)
    assert all(a<b and b==c for (a,b,_),(c,_,_) in zip(charges,charges[1:]))
    assert t(marks[0][0])==near and t(marks[-1][1])==middle
    assert all(d[1]==e[0] for d,e in zip(marks,marks[1:]))
    assert all(ends[j]<=t(a)<t(b)<=ends[j+1] and 0<r<=p for a,b,j,p,r in marks)
    assert alpha(near,near)<t(505)
    assert alpha(near,middle)<t(580)
    assert alpha(middle,middle)<t(620)
    assert alpha(2,near,middle)>t(340)
    assert alpha(2,2,middle)>t(350)
    assert alpha(2,near,near)>t(490)
    points=sorted(set([edge]+[r for _,r,_ in charges]+[Q(-1)]))
    opts=[(Q(2),None,0)]+[(t(a),t(b),r) for a,b,j,p,r in marks]
    for lo,hi,p in opts:
        total=0
        for a,b in zip(points,points[1:]):
            q=next(q for l,r,q in charges if l<=a<b<=r)
            extras=W if s<=a<edge else 3000*(t(500)-X) if edge<=a<t(500) else P()
            f=q+extras+2*p
            # Li sign suffices when this is identically zero.
            if not f:continue
            u=max(a,alpha(2,2,hi)) if hi else a
            v=min(b,alpha(near,near,lo))
            if u>=v:continue
            print('NN',lo,hi,p,u,v,flush=True)
            total+=verify_box((N,N,(u,v)),0,0,f/10**6,lo,hi)
        print('NN total',total,flush=True)
    total=0
    for a,b,j,p,r in marks:
        D=(t(a),t(b))
        print('NM',D,p,r,flush=True)
        if b<=2060:
            total+=verify_box((N,D,(-1,t(-200))),0,j,P([Q(25,10**6)]))
        total+=verify_box((N,D,(t(100),t(300))),0,j,P([Q(p,10**6)]))
        if p>r:
            total+=verify_box((N,D,(t(490),t(580))),0,j,P([Q(p-r,10**6)]),Q(2),near)
        total+=verify_box((N,D,(t(300),t(580))),0,j,P([Q(p,10**6)]),near)
        total+=verify_box((N,D,(t(340),t(580))),0,j,P([Q(2*p+pm,2*10**6)]),near,middle)
    print('NM total',total,flush=True)
    total=0
    Ds=[(near,ends[1]),(ends[1],ends[2]),(ends[2],middle)]
    for (j,d),(k,e) in combinations_with_replacement(enumerate(Ds),2):
        print('MM',d,e,flush=True)
        total+=verify_box((d,e,(t(300),t(620))),j,k,P([Q(pm,10**6)]),near)
    print('MM total',total,'pair boxes',dict(all_stats),flush=True)
if __name__=='__main__':verify()
