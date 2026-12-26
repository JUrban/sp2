"""Sample exact-rational cancellations in the large-dimension angular proof."""
from fractions import Fraction as Q
from math import prod
if not __debug__:
    raise RuntimeError("Enable assertions")


def rising(x, end, start):
    """(x)_end / (x)_start with small index differences even at large n."""
    assert min(end,start)>=0 and abs(end-start)<=4
    if end<start:
        return 1/rising(x,start,end)
    return prod((Q(x)+d for d in range(start,end)),start=Q(1))


def quotient(n,target,base):
    """Use the symmetric triple product (4), divided by h_l."""
    c=Q(n-2,2)
    a,b=sum(target)//2,sum(base)//2
    assert 2*a==sum(target) and 2*b==sum(base)
    assert a>=max(target) and b>=max(base)
    ans=rising(2*c,a,b)/rising(c+1,a,b)
    for i,j in zip(target,base):
        ans*=(c+i)/(c+j)*rising(c,a-i,b-j)/rising(1,a-i,b-j)
    l,m=target[2],base[2]
    hratio=(c+l)/(c+m)*rising(2*c,l,m)/rising(1,l,m)
    return ans/hratio


def up(n,i,j,l):
    base=(i,j,l)
    exact=quotient(n,(i,j,l+2),base)
    w=Q(1,n)
    g,d,z=Q(i+j,2*n),Q(i-j,2*n),Q(l,n)
    u=g-z/2
    half=Q(1,2)
    fac=((z+w)/(z+2*w))/(1-4*d*d/(z+2*w)**2)
    ratio=(fac*((1+z-2*w)**2-4*d*d)/((1+z-2*w)*(1+z-w))
           *(1-2*w+z+u)/(half+z+u)*u/(half-2*w+u))
    assert ratio==exact
    return ratio


def middle(n,k,i,j,l):
    q=(i+j+l)//2
    c=Q(n-2,2)
    exact=quotient(n,(i,j-2,l),(i,j,l))
    formula=((c+j-2)/(c+j)*(c+q)/(2*c+q-1)*Q(q-i,q-j+1)
             *(c+q-j)/(c+q-i-1)*(q-l)/(c+q-l-1))
    assert exact==formula and exact<Q(4*k,5*(n+k))
    r=up(n,i,j,l)
    if j>=k-2:
        assert Q(1,10000)<r<4


def low(n,k,l):
    i,j=k,k-l%2
    r=up(n,i,j,l)
    def a(m):
        return Q(m,n+2*m-2)
    d=a(l)*a(l-1)/up(n,i,j,l-2) if l>=2 else 0
    z=d+a(l)*(1-a(l-1))+(1-a(l))*a(l+1)+(1-a(l))*(1-a(l+1))*r
    assert z<Q(3,10)
    if l%2==0:
        q=k+l//2
        c=Q(n-2,2)
        formula=((c+k-1)/(c+k))**2*(c+q)/(2*c+q-1)*(q-l)/(c+q-l-1)
        assert quotient(n,(k-1,k-1,l),(k,k,l))==formula and formula>Q(1,50)
    for x in range(k-2,k+2):
        for y in [k-1,k]:
            if (x+y+l)%2==0 and l>=abs(x-y):
                assert quotient(n,(x,y,l),(i,j,l))<20000


def test():
    count=[0,0,0]
    for n in (10**10,10**10+7,10**11,10**20+1):
        for k in ((6*n+99)//100,6125*n//100000,78*n//1000):
            for l in [0,1,2,3,n//10000,n//25,6*n//100]:
                low(n,k,l)
                count[0]+=1
            for i in [k,k-1]:
                for j in [k,k-1,k-2,k-n//100000+1]:
                    for l in [n//20+1,n//10,2*k-n//2000-2]:
                        middle(n,k,i,j,l+(i+j+l)%2)
                        count[1]+=1
            for i in range(k-2,k+2):
                for j in [k,k-1]:
                    for l in [2*k-15*n//10000+2,i+j-2]:
                        assert up(n,i,j,l+(i+j+l)%2)<Q(4,1000)
                        count[2]+=1
    print("PASS exact-rational low, middle, high samples",*count)


if __name__=="__main__":
    test()
