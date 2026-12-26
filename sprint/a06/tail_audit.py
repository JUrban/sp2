"""Independent exact checks of local ratio derivatives and selected finite coefficients."""
from flint import fmpz,fmpq,fmpq_series,arb
from rate import ratio,weights
from quadratic import dj,estimates
if not __debug__:
    raise RuntimeError('Enable assertions')


def expansion(n,i,j,l):
    """Coefficient of C_l from binomials for even n."""
    assert n%2==0 and (i+j+l)%2==0
    q=(i+j+l)//2
    assert q>=max(i,j,l)
    choose=fmpz.bin_uiui
    h=n//2
    a=fmpq(choose(n+q-1,q),choose(h+q,q))
    for k in (q-i,q-j,q-l):
        a*=choose(h+k-1,k)
    return a*fmpq(h+l,h*choose(n+l-1,l))


def one(n,i,j,l):
    # All polynomials below are in an increment to z=l/n.
    X=fmpq_series([0,1],prec=3)
    def r(l):
        x=l+n*X
        q=(i+j+x)/2
        y=((x+1)*(x+2)*(n+2*x+4)/((n+x)*(n+x+1)*(n+2*x))
           *(n+q)/(n//2+q+1)*(q-x)/(n//2+q-x-1))
        for t in (i,j):
            y*=((n//2+q-t)/(q-t+1))
        return y
    def a(l):
        x=l+n*X
        return x/(n+2*x-2)
    def b(l):
        x=l+n*X
        return (n+x)/(n+2*x+2)
    t=r(l)
    assert t[0]==expansion(n,i,j,l+2)/expansion(n,i,j,l)
    m=a(l)*a(l-1)/r(l-2)
    p=b(l)*b(l+1)*t
    mid=a(l)*b(l-1)+b(l)*a(l+1)
    f=m+p+mid
    args=tuple(arb(x) for x in (fmpq(l,n),fmpq(i+j-l,2*n),fmpq(i-j,2*n),fmpq(1,n)))
    rat,dr=ratio(*args)
    assert rat.contains(t[0]) and dr.contains(t[1]/t[0])
    assert dj(*args).contains(2*t[2]/t[0]-(t[1]/t[0])**2)
    for enclosure,exact in zip(weights(*args),(f[0],m[0],p[0],f[1])):
        assert enclosure.contains(exact)
    for upper,exact in zip(estimates(*args),(f[0],abs(f[1]),abs(m[1])+abs(p[1]),2*abs(f[2]))):
        assert upper>=arb(exact).lower()

    # Fourth power compared to direct multiplication at this index.
    v={j:fmpq(1) for j in range(-4,5)}
    for _ in range(4):
        v={j:v[j]-(a(k)*a(k-1)/r(k-2))[0]*v[j-1]
                 -(b(k)*b(k+1)*r(k))[0]*v[j+1]
                 -(a(k)*b(k-1)+b(k)*a(k+1))[0]*v[j]
           for j in range(min(v)+1,max(v))
           for k in [l+2*j]}
    if n>=100000:
        assert v[0]>fmpq(-7900000,n*n)


if __name__=='__main__':
    count=0
    for n in (6000,10000,100000,120000):
        k=3*n//50
        for offset in (1,5,10,20):
            i,j=k-1,k-offset
            for z in (44,55,68):
                l=i+j-2*(z*n//20000)
                one(n,i,j,l)
                count+=1
    print('PASS',count,'exact binomial, rational derivative and coefficient checks')
