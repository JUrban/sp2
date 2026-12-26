"""Small sectors and reductions to paired A witnesses."""
from ends import *
S3=112*U//100
S4=104*U//100
S5=112*U//100
V5=136*U//100
W0=1767000000
W4=1070000000
W5=1350000000
def verify_empty():
    assert 2*cap(U)<budget(W0)
    assert 2*cap(U)+S_COST<=budget(angleS(0,0,1))
    print('empty',check(lambda a,b:budget(gmin(*a,*b,2*U))>=cap(a[0])+cap(b[0]),(S3,P[0]),(U,P[0])))
    # Up through squared radius 1/2.
    for j in [3,4,5]:
        dj=gmin(U,S3,L[j],2*U,H[j])
        if j==5:assert 2*dj>W0
        for k in [3,4]:
            dk=gmin(U,S3,L[k],2*U,H[k])
            z=gmin(L[j],2*U,L[k],2*U,sep(k,j))
            assert dj+dk+z>W0
    assert 2*gmin(U,S3,3*U//2,2*U,2*U)>W0
    assert gmin(U,S3,H[3],2*U,H[3])+gmin(U,S3,H[2],2*U,H[2])+gmin(H[2],2*U,H[3],2*U,sep(2,3))>W0
def verify_three():
    goal=9500000
    assert check(lambda a,b:end(3,a,b)>=goal,(L[3],P[3]),(S3,P[0]))
    assert check(lambda a,b:end(3,a,b,minangle=1250000000)>=goal,(L[3],P[3]),(U,S3))
    assert check(lambda a,b:all(end(3,a,b,k)>=goal for k in range(1,13)),(L[3],P[3]),(U,P[0]))
    assert gmin(U,S3,L[2],M,H[2])+gmin(L[2],M,L[3],M,sep(2,3))>1250000000
    d=Q(285,1000)
    assert 1/(4*(2-r(S3)))<d
    u=ceildiv(114*U,100)
    assert gmin(U,S3,L[2],S3-H[2],H[2])+gmin(U,S3,L[3],u,H[3])>shadow(L[2],d)+shadow(L[3],d)
    print('three pass')
def first_other(j,X=2*U):
    a=H[j] if j else 2*U
    m=L[j] if j else 3*U//2
    return check(lambda x:gmin(U,S4,*x,a)+gmin(*x,L[4],X,sep(4,j))>W4,(m,2*U))
def verify_four():
    goal=2400000
    assert check(lambda a,b:end(4,a,b)>=goal,(L[4],P[4]),(S4,P[0]))
    assert check(lambda a,b:end(4,a,b,minangle=W4)>=goal,(L[4],P[4]),(U,S4))
    # Other high sites need at least type-5 anchor gap and at least 1/4 to the B.
    print('four', [first_other(j,M if j!=1 else 3*U//2) for j in (0,1,2,3,4,5)])
    assert 1/(4*(2-r(S4)))<Q(5,18)
    top=S4-U//4
    small=gmin(U,S4,U,3*U//2,U)
    big=shadow(L[1],Q(1,2))+shadow(U,Q(1,2))
    assert big-small<gmin(L[1],top,L[1],top,U)
    # Endpoint of the long type-4 wedge inequality.
    x=r(3*U//2)
    assert x.sqrt()*(3-x)/(8*(4-x).sqrt())>(x.sqrt()/2).acos()/(2*arb.pi())
def full5(a,b,d,n=0,limit=0,k=0):
    x,X=a;s,S=b;v,V=d
    alpha=max(gmin(x,X,s,S,H[5]),angleS(0,5,n),limit)
    gamma=max(gmin(x,X,v,V,H[5]),angleS(0,5,k))
    return budget(alpha+gamma)>=cap(s)+cap(v)+2*cap(x)+(n+k)*S_COST
def verify_five():
    a=(L[5],P[5]);b=(U,P[0])
    print('five S',check(lambda x,s,t:all(full5(x,s,t,n,k=k) for n in range(1,13) for k in range(13-n)),a,b,b))
    print('five first',check(full5,(V5,P[5]),b,b),check(full5,a,(S5,P[0]),b))
    print('five angle',check(lambda x,s,t:full5(x,s,t,limit=W5),a,b,b))
    # A2 outside or inside, respectively.
    g=gmin(U,S5,L[5],V5,H[5])
    assert g+gmin(U,S5,L[2],M,H[2])>shadow(L[5],Q(25,64))+shadow(L[2],Q(25,64))
    def exclude(j,x,y):
        u=gmin(*x,*y,sep(5,j))
        return gmin(*y,U,S5,H[j])+u>W5 or shadow(x[0],Q(25,64))+shadow(y[0],Q(25,64))<u
    print('five A2',check(lambda x,y:exclude(2,x,y),(L[5],V5),(L[2],M)))
    print('five A1',check(lambda x,y:exclude(1,x,y),(L[5],V5),(U//2,M)))
    top=S5-U//4
    small=gmin(L[5],V5,L[1],top,U)
    big=shadow(L[1],Q(25,64))+shadow(L[5],Q(25,64))
    assert big-small<gmin(L[1],top,L[1],top,U)
def main():
    verify_empty()
    verify_three()
    verify_four()
    verify_five()
if __name__=='__main__':main()
