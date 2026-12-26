"""Cross-check inverse moments by direct Taylor arithmetic on Gegenbauer polynomials."""
from verify import arb,ctx,HERE,shape,jacobi,envelope
import csv


def Gegenbauer(n,k,t):
    # Coefficients through order four of C_j(t+x) in the formal variable x.
    prev = [arb(0)]*5
    curr = [arb(1)]+[arb(0)]*4
    for j in range(k):
        new = [((2*j+n)*(t*curr[i]+(curr[i-1] if i else 0))
                -(n+j-1)*prev[i])/(j+1) for i in range(5)]
        if j==k-1:
            return prev,curr,new
        prev,curr = curr,new


def audit(n,k,b,u,left,right):
    s = jacobi(n,k,b,u,left,right)
    L,V,W = shape(n,k,b,u,s)

    def coefficients(t):
        prev,curr,nxt = Gegenbauer(n,k,t)
        return [r+(1-b+u)*q+u*(1-b)*p for p,q,r in zip(prev,curr,nxt)]
    lo,hi = coefficients(left),coefficients(right)
    # R(t) is real-rooted and has exactly one zero in [left,right].
    # Signs +,+,... on its positive-order jets at left ensure monotonicity.
    assert lo[0] < 0 < hi[0]
    assert all(x>0 for x in lo[1:])
    vals = [x.union(y) for x,y in zip(lo,hi)]
    U = vals[2]/vals[1]
    directV = U**2-2*vals[3]/vals[1]
    directW = 3*vals[4]/vals[1]-U**3/2+3*U*directV/2
    directL = 2*U+b/(1+s)-(n-3)*s/(1-s*s)
    for x,y in ((directL,L),(directV,V),(directW,W)):
        assert x.overlaps(y) and abs(x/y-1)<arb('.00001')


if __name__ == '__main__':
    with (HERE/'certificates.csv').open() as f:
        rows = list(csv.DictReader(f))
    for row in rows:
        n,k,b = map(int,(row['dimension'],row['degree'],row['parity']))
        ctx.prec = 200+2*k
        audit(n,k,b,*map(arb,(row['u'],row['left'],row['right'])))
    print('PASS direct Taylor checks for',len(rows),'angular polynomials')
    even = [
        (97,7,'0.35273689107883305','0.35273689107883904','3.807342'),
        (128,9,'0.36955497123673525','0.36955497123674125','3.856394'),
        (256,17,'0.39857739137830706','0.39857739137831305','3.927083'),
        (512,32,'0.41232335734579195','0.41232335734579795','3.961233'),
        (1024,64,'0.42921736749634454','0.42921736749635053','3.978669'),
        (2048,127,'0.43830835543776342','0.43830835543776941','3.988023'),
        (4096,253,'0.44427618670483571','0.44427618670484170','3.993154')]
    for n,k,l,r,D in even:
        ctx.prec = 200+2*k
        u = arb(1)/2
        audit(n,k,1,u,arb(l),arb(r))
        s = jacobi(n,k,1,u,arb(l),arb(r))
        assert envelope(n,k,1,u,s,arb(D)) < 0
    print('PASS direct Taylor and radial sign checks for',len(even),'even examples')
