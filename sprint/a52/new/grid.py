"""Finite rectangular grids for the 35 orthogonal-group code estimates."""
from spec import I,hull,lower,upper,log,entropy,additional,classic,pi,table

m=I(5*10**10)
N=2*m+1
eps=I('6e-9')
def orthogonal(a,b,widths):
    r=len(a)
    q=hull(I(0),1/N)
    # Exact Weyl shifts, allowing floor and interval errors independently.
    A=[x-hull(I(0),I(w)/N) for x,w in zip(a,widths)]
    B=[x-q for x in b]
    assert B[-1]>I('5e-7') and A[0]<I('.25')
    assert all(x>y+4*q for x,y in zip(A,B))
    assert all(x>y+4*q for x,y in zip(B,A[1:]))
    assert all(x>2*y for x,y in zip(B,B[1:]))
    roots=[x-i*q for i,x in enumerate(A)] + [-1-x+(i+2)*q for i,x in enumerate(A)]+[-r*q]
    minor=[x-(i+1)*q for i,x in enumerate(B)] + [-1-x+(i+2)*q for i,x in enumerate(B)]
    def distance(x,y):
        z=x-y if x>y else y-x
        assert z>0
        return z
    def vertex(i):
        result=I(1)
        for x in minor:
            result*=distance(x,roots[i])
        for j,y in enumerate(roots):
            if i!=j:
                result/=distance(y,roots[i])
        assert result>0
        return result
    return 2*sum((1-I(5)/w**2)*(vertex(i)*vertex(i+r)).sqrt() for i,w in enumerate(widths[:r]))

def verify():
    assert 1+log(3000/eps)<m*eps
    low=[]
    for x,e in classic:
        x,e=I(x),I(e)
        w=3000
        u=1-I('.3183')/x
        a=(1/(1-u*u).sqrt()-1)/2+I('6e-8')
        z=a-I('3.01e-8')
        assert 0<z<a<I('.25') and (w+2)/N<a-z
        excess=2*(1-I(5)/w**2)*(z*(1+z)).sqrt()/(1+2*a)-u
        slack=1+log(x)+e-2*entropy(a)
        assert excess>eps and slack>eps
        low.append((excess,slack))
    print("Gegenbauer",*[min((v[i] for v in low),key=lambda x:x.lo).display(14) for i in [0,1]])
    assert 3+3*log(2500)+72+log(64/eps)<log(10**80)
    assert log(10**80*N**3)<m*eps
    low=[]
    for x,e,row in additional:
        x,e=I(x),I(e)
        r=len(row)//2
        a,b=list(map(I,row[:r])),list(map(I,row[r:]))
        rho=orthogonal(a,b,[2500]*r)
        excess=rho-1+I('.3183')/x
        slack=1+log(x)+e-2*sum(entropy(v)-entropy(z) for v,z in zip(a,b))
        assert excess>eps and slack>eps
        low.append((excess,slack))
    print("Orthogonal",*[min((v[i] for v in low),key=lambda x:x.lo).display(14) for i in [0,1]])

if __name__=='__main__':
    verify()
