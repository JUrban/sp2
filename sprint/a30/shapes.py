"""Cross-check cyclic geometry without importing the original triangle routines."""
from bisect import bisect_right
from functools import lru_cache
from itertools import combinations_with_replacement
from math import isqrt
import sys
import time
from flint import fmpq as Q, fmpq_poly as P, arb, arb_poly as A, ctx
from caps import gegenbauer
from density import shell_data, kernel, dimensions, witness, positive_unit


def angular(n,coeff,cap,monotone=False):
    terms = [v*p/p(1) for v,p in zip(coeff,gegenbauer(n,len(coeff)-1))]
    a = sum(terms,P([]))
    assert a(1)==sum(coeff)
    positive_unit(-A(a)(A([-1,arb(1+cap)])))
    if monotone:
        assert min(a.derivative()(P([Q(1,2),1])).coeffs())>=0

    @lru_cache(maxsize=2048)
    def expand(i):
        center = arb(Q(i,4096))
        shifted = A(a)(A([center,1]))
        return center,shifted,shifted.derivative()

    def evaluate(t,derivative=False):
        center,f,df = expand(round(float(t.mid())*4096))
        x = t-center
        return (f(x),df(x)) if derivative else f(x)
    return evaluate


def short(evaluate,X,Y,m,count):
    """Prove the cyclic inequality after multiplication by exp(phi(W))."""
    valid = 0

    def verify(i,j,left,right,low,high,depth):
        nonlocal valid
        if left>high:
            return
        high_u,low_w = min(right,high),max(left,low)
        U = arb(left).union(arb(high_u))
        W = arb(low_w).union(arb(high))
        u = U.sqrt()
        w = W.sqrt()
        a,ap = evaluate((1+U-W)/(2*u),True)
        b,bp = evaluate((1+W-U)/(2*w),True)
        c,cp = evaluate((U+W-1)/(2*u*w),True)
        ew = (Y[j]+m[j]*(W-X[j])).exp()
        eu = (Y[i]+m[i]*(U-X[i])).exp()
        if a*ew+b*eu+c<0:
            valid += 1
            return
        du = (ap*ew*(U+W-1)/(4*U*u)+eu*(m[i]*b-bp/(2*w))+
              cp*(1+U-W)/(4*U*u*w))
        dw = (bp*eu*(U+W-1)/(4*W*w)+ew*(m[j]*a-ap/(2*u))+
              cp*(1+W-U)/(4*W*u*w))
        # Affine extension is valid on the whole box, including U>W.
        s = (left+high_u)/2
        t = (low_w+high)/2
        v = arb(s).sqrt()
        z = arb(t).sqrt()
        mid = (evaluate((1+s-t)/(2*v))*arb(Y[j]+m[j]*(t-X[j])).exp()+
               evaluate((1+t-s)/(2*z))*arb(Y[i]+m[i]*(s-X[i])).exp()+
               evaluate((s+t-1)/(2*v*z)))
        h = abs(du)*(s-left)
        k = abs(dw)*(t-low_w)
        if mid+h+k<0:
            valid += 1
            return
        assert depth<82,(i,j,left,right,low,high,mid,h,k)
        if h.upper()>k.upper():
            verify(i,j,left,s,low_w,high,depth+1)
            verify(i,j,s,high_u,low_w,high,depth+1)
        else:
            verify(i,j,left,high_u,low_w,t,depth+1)
            verify(i,j,left,high_u,t,high,depth+1)
    for i,j in combinations_with_replacement(range(count),2):
        verify(i,j,X[i],X[i+1],X[j],X[j+1],0)
    return valid


def mixed(ang,phi,r,indices):
    i,j,k=indices
    a,b,c = ang[i,j],ang[i,k],ang[j,k]
    valid = 0

    def lower_angle(u,w):
        return (1+u-w)/(2*arb(u).sqrt())

    def upper_angle(u,w):
        return (u+w-1)/(2*arb(u*w).sqrt())

    def verify(l,h,p,q,depth):
        nonlocal valid
        l,h,p,q = l,min(h,q),max(l,p),q
        if l>h or p>q:
            return
        T = max(r[i],r[j]/h,r[k]/q)
        if T>min(r[i+1],r[j+1]/l,r[k+1]/p):
            return
        alpha = lower_angle(p,h).union(lower_angle(q,l))
        beta = upper_angle(l,p).union(upper_angle(h,q))
        last = max(arb(0),c(beta).upper())
        scale = arb(phi(T)-phi(T*l)).exp()
        pair = b(alpha).upper()+scale*last
        if pair<0:
            valid += 1
            return
        angle = lower_angle(l,q).union(lower_angle(h,p))
        weight = arb(phi(T*h)-phi(T*p)).exp() if h<p else arb(1)
        if a(angle)+weight*pair.upper()<0:
            valid += 1
            return
        assert depth<82,(indices,l,h,p,q)
        if h-l>q-p:
            y = (l+h)/2
            verify(l,y,p,q,depth+1)
            verify(y,h,p,q,depth+1)
        else:
            y = (p+q)/2
            verify(l,h,p,y,depth+1)
            verify(l,h,y,q,depth+1)

    verify(max(Q(1),r[j]/r[i+1]),r[j+1]/r[i],
           max(Q(1),r[k]/r[i+1]),r[k+1]/r[i],0)
    return valid


def geometry(n,record):
    if not Q(record['C']):
        return 'radial-only'
    if n==51:
        return 'power-profile: see separate verification'
    ctx.prec=max(224,n+112)
    X,Y,m,split,data = shell_data(n,kernel(n,record))
    shell_count = len(split)+1
    r = [Q(1)]+[X[i] for i in split]+[X[-1]]
    ang = {}
    for (i,j),coeff in data.items():
        assert len(coeff)>1
        cap = Q(1,2)
        if i==j and i>0 and n<=48:
            cap = 1-r[i]/(2*r[i+1])
        if i+1<j:
            # First cosine <= sqrt(shorter/longer)/2.
            grid = 10**20
            cap = Q(isqrt(int(grid**2*r[i+1]/(4*r[j])))+1,grid)
            assert cap**2>=r[i+1]/(4*r[j])
        ang[i,j] = angular(n,coeff,cap,i==j==0)
    for deg in range(max(map(len,data.values()))):
        matrix = [[Q(0)]*shell_count for _ in range(shell_count)]
        for (i,j),coeff in data.items():
            if deg<len(coeff):
                matrix[i][j]=matrix[j][i]=coeff[deg]
        # Exact semidefinite elimination, including zero diagonals.
        for i in range(shell_count):
            row = matrix[i]
            assert row[i]>=0
            if row[i]==0:
                assert not any(row[i:])
                continue
            for j in range(i+1,shell_count):
                for k in range(i+1,shell_count):
                    matrix[j][k] -= row[j]*row[k]/row[i]
    count = split[0] if split and n<=48 else len(m)
    single = short(ang[0,0],X,Y,m,count)
    def phi(v):
        assert X[0]<=v<=X[-1]
        j = min(len(m)-1,bisect_right(X,v)-1)
        return Y[j]+m[j]*(v-X[j])
    cross = sum(mixed(ang,phi,r,idx)
                for idx in combinations_with_replacement(range(shell_count),3)
                if idx[0]!=idx[-1])
    return f"short={single} mixed={cross}"


if __name__=="__main__":
    for n in list(map(int,sys.argv[1:])) or dimensions():
        start=time.process_time()
        record,digest = witness(n)
        print(n,geometry(n,record),digest,round(time.process_time()-start,3),flush=True)
