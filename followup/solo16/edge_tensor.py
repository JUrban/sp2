"""Expose the isosceles boundary of the triangle proof to the harmonic LP."""
from math import comb,isqrt
from flint import fmpz_mat, fmpq as Q, fmpq_poly
import numpy as np
from check_mid import cap_data,dyad,gegen,approx
from midpoint import Cone

def boundary_columns(pairs,deg,k,T):
    """Bernstein coefficients along U=1, normalized to the constant column."""
    D=4*deg+6*k
    n=2**16
    b=isqrt(int((T*n*n).floor()))+1-n
    v=fmpq_poly([1,Q(b,n)])
    U=v**(deg+2*k)
    V=v**(2*k)
    x,y=1-v*v/2,v/2
    P=[U*(V*p(x)+2*p(y))-(U-v**deg)*f(y) for p,f in pairs]
    assert all(f.degree()<=D for f in P)
    Z=fmpz_mat([[comb(D-j,i-j) if i>=j else 0 for j in range(D+1)] for i in range(D+1)])
    nums=[q.numer() for q in P]
    dens=[q.denom() for q in P]
    A=Z*fmpz_mat([[q[j] for q in nums] for j in range(D+1)])
    return np.array([[approx(Q(A[i,j]*dens[0],A[i,0]*dens[j])) for j in range(1,len(P))]
                     for i in range(D+1)])

class BoundaryCone(Cone):
    def cyc(self,samples=29):
        basic=super().cyc(samples)
        p,f,c,t,N,A=cap_data(self.row['cap'],self.k,self.shift,Q(1),[Q(0)])
        h=max(p.degree(),f.degree())
        C,Z=fmpq_poly([1]),fmpq_poly([])
        pairs=[(C,Z),(p-1,f)]+[(g/g(1),Z) for g in gegen(16,self.hd)[1:]]
        return np.vstack([basic,boundary_columns(pairs,h,self.k,t)])
