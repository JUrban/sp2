"""Independent label enumeration and certificate checks for t = 24."""
from functools import cache
from itertools import product, permutations, combinations
from math import comb, prod
from fractions import Fraction as F
from mixed import K, load, M

if not __debug__:
    raise RuntimeError("Enable assertions")

V=range(16)
U=(1<<16)-1

def mask(items):
    return sum(1<<x for x in items)


def sites(m):
    return [x for x in V if m>>x&1]


def dist(i,j):
    return (i^j).bit_count()


def perms():
    for shifts in permutations((1,2,4,8)):
        p=[sum(b for j,b in enumerate(shifts) if i>>j&1) for i in V]
        for x in V:
            yield [x^i for i in p]


def caps():
    c=[min(32206,4096*k.bit_count()) for k in range(U+1)]
    for name,rows in load("supports").items():
        m=int(name)
        S=sites(m)
        images=[[g[x] for x in S] for g in perms()]
        group=[[S.index(x) for x in a] for a in images if mask(a)==m]
        assert group
        for p,w,v in rows:
            assert type(p) is int and type(w) is int and all(type(z) is int for z in v)
            assert len(v)==len(S) and 0<=p<=24 and w>=0
        diag,off=[],[]
        for i,j in product(range(len(S)),repeat=2):
            h=dist(S[i],S[j])
            values=[(p,w*sum(v[g[i]]*v[g[j]] for g in group)) for p,w,v in rows]
            for d in range(25):
                if d+h==0 or (d+h>=8 and (d+h)%2==0):
                    val=sum(x*K(24,p,d) for p,x in values)
                    (diag if d+h==0 else off).append(val)
        assert max(off)<0
        upper=(max(diag)-max(off))//(-max(off))
        for a in images:
            k=mask(a)
            c[k]=min(c[k],upper)
    print("Support certificates",len(load("supports")),"star",c[279])
    assert c[279]<=15150
    return c


def spectrum():
    assert 24+comb(24,3)==2048
    assert [i for i in range(25) if K(24,1,i)+K(24,3,i)==0]==[8,12,16]
    for m in range(1,5):
        for profile in combinations(range(24),m):
            hits=[sum(j//4==i for j in profile) for i in range(6)]
            a=F(sum((-1)**i for i in hits),6)
            values=(0,F(1,4)) if hits.count(1)==4 else (prod(1-F(i,2) for i in hits),)
            assert all(abs(3*a+10*b)<=7 for b in values)
    data=load("adjacent")
    for j,x,y,z in data:
        assert all(type(v) is int for v in [j,x,y,z])
        assert 0<=j<=24 and x>=0 and y>=0 and z*z<=x*y
    def val(i,d):
        return sum(r[i]*K(24,r[0],d) for r in data)
    total=2*max(val(3,d) for d in range(6,25,2))
    for s,m in enumerate([3900,3500],1):
        total+=F(val(s,0)+(m-1)*max(val(s,d) for d in range(8,25,2)),m)
    assert total<0


@cache
def limit(a):
    assert 2985<=a<=4096
    # Direct integer search for the ceiling of the smaller root.
    target=49*4096*(4096-a)
    for x in range(a//2+1):
        if 120*x*(a-x)>=target:
            return 4096-a+x
    raise ValueError(a)


def pairs(adj,cap):
    def outside(m):
        return U & ~(m|adj[m])
    def covers(common):
        available=outside(common)
        x=available
        while True:
            y=available & outside(x)
            if available & outside(y)==x:
                yield x,y
            if not x:
                break
            x=available & (x-1)
    for common,result in [(0,32768),(1,26417),(9,22247),(129,16035)]:
        best=max(cap[x]+cap[y] for x,y in covers(common))
        print("Common labels",sites(common),"exclusive bound",best)
        assert best<=result
    for s in range(M-26417+1,8193):
        assert min(s-4096,4096)>2048
        assert s+max(6*(8192-s)+15150,5*(8192-s)+4*4096)<=M
    for other in (3,15):
        worst=0
        for x,y in covers(1+(1<<other)):
            p,q=cap[x],cap[y]
            # By translation between the two common labels, put the larger at 0.
            s0=(M-p-q)//2+1
            assert s0>=5033
            if other==3:
                assert p+q+8192<=M
            else:
                assert max(s+8192+6*(8192-s) for s in range(s0,8193))<=M
            if s0<=5120:
                assert other==15 and s0>=3900+1024
                assert 10240+min(p,3500*x.bit_count())+q<=M
            for a in range(s0-2048,4097):
                l=limit(a)
                left=min(p,sum(l if i.bit_count()==2 else 4096 for i in sites(x)))
                right=q
                if other==15 and x==0:
                    assert s0-a>0 and a>3172
                    right=min(q,y.bit_count()*(4096-s0+a))
                worst=max(worst,left+right+a+2048+(6144 if other==15 else 4096+l))
        print("Two common labels, distance",other.bit_count(),"bound",worst)
        assert worst<=M


def rest(adj,near,cap):
    assert all(a+limit(a)<=4096+855 for a in range(3000,4097))
    assert all(a+limit(a)+6144<=11000 for a in range(3453,4097))
    assert 8192*2//3+4096==9557 and 3000+2048+4096<9557
    even=mask(i for i in V if i.bit_count()%2==0)
    # The combined support score in half units is the maximum over
    # sets of unit entries. All other unblocked entries take value 1/2.
    H=[x for x in range(U+1) if not x&near[x]]
    @cache
    def val(z):
        return max((z & ~near[h]).bit_count()+h.bit_count() for h in H if h&z==h)
    @cache
    def cost(z):
        if not z:
            return 0
        i,*ss=sites(z)
        v=z^(1<<i)
        return min([8192+cost(v)]+[11000+cost(v^(1<<j)) for j in ss if dist(i,j)==2])
    by_size=[0]*9
    for z in range(U+1):
        y=adj[z]^U
        if adj[y]^U==z:
            assert val(z)+val(y)<=16
        if z&even==z:
            n=z.bit_count()
            by_size[n]=max(by_size[n],cap[z])
        if z&even and z&~even and z.bit_count()>2 and not adj[z]&z:
            assert cost(z)+4096*(y&~z).bit_count()<=M
    for n in range(5,9):
        by_size[n]=min(by_size[n],by_size[4]*n//4)
    best=max(by_size[i]+by_size[j]+1024*(i+j)+4096*(8-i-j)
             for i in range(9) for j in range(9-i))
    print("No A, all active labels even",best)
    assert best<=37682
    assert 4*9557==38228 and 15150+4*5120==35630


def audit():
    spectrum()
    cap=caps()
    adj=[0]*(U+1)
    near=[0]*(U+1)
    for x in range(1,U+1):
        high=x.bit_length()-1
        z=x^(1<<high)
        adj[x]=adj[z] | mask(i for i in V if dist(high,i)==1)
        near[x]=near[z] | mask(i for i in V if dist(high,i)==2)
    pairs(adj,cap)
    rest(adj,near,cap)


if __name__=="__main__":
    audit()
