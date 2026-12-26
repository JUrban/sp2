# From sprint/a19/bv3/triangle.py at 1398b72.
"""Check a weighted cyclic inequality by integer bivariate Bernstein signs."""
from math import comb,isqrt
from flint import fmpz_mat as Mat, fmpz as Z


def coefficients(p,k):
    d=p.degree()
    m=3*d+2*k
    A=Mat(m+1,m+1)
    numerator=p.numer()
    assert p.denom()>0
    for j in range(d+1):
        a=numerator[j]*2**(d-j)
        for i in range(j+1):
            t=a*comb(j,i)
            for l in range(j-i+1):
                h=t*comb(j-i,l)
                A[d-j+2*i,d-j+2*l]+=(-1)**(j-i-l)*h
                u,v=d+2*k+2*i,d-j+2*l
                A[u,v]+=(-1)**i*h
                A[v,u]+=(-1)**i*h
    return A


def transform(m):
    return Mat([[comb(m-j,i-j) if i>=j else 0 for j in range(m+1)] for i in range(m+1)])


def certify(p,k,T):
    """Clear denominators on 1 <= U <= V <= sqrt(T), using an outer dyadic endpoint."""
    assert k>=0 and 1<T<2
    m=3*p.degree()+2*k
    D=4*p.degree()+2*k
    A=coefficients(p,k)
    L=Mat([[comb(j,i) for j in range(m+1)] for i in range(m+1)])
    M=L*A*L.transpose()
    den=Z(2**16)
    num=Z(isqrt(int(T.p*den*den//T.q))+1)-den
    assert num>0 and (den+num)**2>T*den**2
    powers=[num**i*den**(D-i) for i in range(D+1)]
    C=Mat(D+1,m+1)
    for i in range(m+1):
        for j in range(m+1):
            if i+j>D: assert not M[i,j]
            else: C[i+j,i]=M[i,j]*powers[i+j]
    F=transform(D)*C*transform(m).transpose()
    assert all(v<0 for v in F.entries()), 'triangle coefficients'
    return (D+1)*(m+1)
