"""Exact signs for the four-dimensional local estimate. No search inputs."""
from functools import lru_cache
from math import comb, lcm
import numpy as np
from flint import fmpq as Q, fmpq_mpoly_ctx as ctx

if not __debug__:
    raise RuntimeError("Run without -O")

V = Q(787458,100000)
B = Q(117228,10**6)
A = V+24*B
C,D = Q(29374,10**6),Q(5043,10**6)
pi_lo,pi_hi=Q(3141592653589793,10**15), Q(3141592653589794,10**15)
# Coefficients in t=3q-2. The constant term includes a downward shift.
poly=[42886537886, 133054990397, 33796648343, -43106237958,
      28925483366, -16840137623, 9309001448, -5052857416,
      2691297916, -1326973651, 698073595, -544536294,
      282300673, 46870805, -23452585, -98459556, 50562397]
poly=[Q(x,10**12) for x in poly]


def atan_inv(x,n):
    return sum(Q((-1)**i,(2*i+1)*x**(2*i+1)) for i in range(n))


def pi_bounds():
    # Machin's formula and alternating series.
    assert pi_lo<16*atan_inv(5,14)-4*atan_inv(239,5)
    assert pi_hi>16*atan_inv(5,15)-4*atan_inv(239,4)


def transform(array,mat,axis):
    return np.moveaxis(np.tensordot(mat,array,axes=(1,axis)),0,axis)


@lru_cache(None)
def basis(n):
    rows=[[Q(comb(i,j),comb(n,j)) if i>=j else Q(0)
           for j in range(n+1)] for i in range(n+1)]
    den=lcm(*(int(x.denominator) for row in rows for x in row))
    return np.array([[int(x*den) for x in row] for row in rows],dtype=object)


@lru_cache(None)
def bisect(n):
    return np.array([[comb(i,j)*2**(n-i) for j in range(n+1)]
                     for i in range(n+1)],dtype=object)


def subdivisions(array,depth=0):
    if array.min()>=0:
        return 1,depth
    assert depth < 60, "unresolved Bernstein box"
    axis=depth%array.ndim
    M=bisect(array.shape[axis]-1)
    left=transform(array,M,axis)
    right=transform(array,M[::-1,::-1],axis)
    a,i=subdivisions(left,depth+1)
    b,j=subdivisions(right,depth+1)
    return a+b,max(i,j)


def certify(name,f,*ranges):
    gens=f.context().gens()
    assert len(gens)==len(ranges)
    f=f.compose(*(a+(b-a)*x for x,(a,b) in zip(gens,ranges)))
    degrees=list(map(int,f.degrees()))
    array=np.zeros(tuple(n+1 for n in degrees),dtype=object)
    den=lcm(*(int(x.denominator) for x in f.coeffs()))
    for index,x in f.terms():
        array[index]=int(x*den)
    for i,n in enumerate(degrees):
        array=transform(array,basis(n),i)
    leaves,depth=subdivisions(array)
    print(f"{name}, degrees {degrees}, {leaves} leaves, max depth {depth}",flush=True)


def base_score():
    y,=ctx.get(("y",)).gens()
    q=y*y
    J=0
    N=20
    # (1+q z^2)^-2=(4/9) sum (i+1)((1-2q z^2)/3)^i.
    for i in range(N+1):
        J+=Q(4*(i+1),9*3**i)*sum(Q(comb(i,j),2*j+3)*(-2*q)**j for j in range(i+1))
    J+=Q(4,27*3**(N+1))*(Q(3*(N+2),2)+Q(3,4))
    P=sum(a*(3*q-2)**i for i,a in enumerate(poly))
    f=y**3*(1-6*A/pi_lo**2*J-P)+3*B/pi_hi
    certify("angular polynomial",f,(Q(57735,10**5),1))


def integrated():
    b,c,d=ctx.get(("b","c","d")).gens()
    # Angular moments for q=(b-1)+(c-b)u^2+(d-c)u^2 v^2.
    coeffs={}
    for n,a in enumerate(poly):
        for j in range(n+1):
            for k in range(n-j+1):
                i=n-j-k
                moment=sum(Q((-1)**l*comb(j,l),2*(k+l)+1) for l in range(j+1))
                coeffs[(i,j,k)]=a*comb(j+k,k)*moment/(n+1)
    P=b.context().from_dict(coeffs).compose(3*b-5,3*c-5,3*d-5)
    # e=3-4/b, t/c=2-3/c, k/d=5/2-4/d.
    F=b**2*c**2*d*P/2
    T=c*d*(b*c-4*c+3*b)
    S=2*(2*b*c*d-4*c*d-6*b*d+8*b*c)
    certify("two transfers",F+C*T+D*S,(Q(4,3),Q(11,7)),(Q(3,2),Q(28,17)),(Q(8,5),Q(17,10)))
    certify("one transfer",F+C*T,(Q(4,3),Q(3,2)),(Q(3,2),Q(8,5)),(Q(17,10),Q(9,5)))
    certify("large third radius",P,(Q(4,3),2),(Q(8,5),2),(Q(17,10),2))
    certify("large fourth radius",P,(Q(4,3),2),(Q(3,2),2),(Q(9,5),2))


def shifts():
    y,z=ctx.get(("y","z")).gens()
    q=y*y
    s=q*(1-z*z)
    den=(1+s/2)*(1+Q(20711,10**5)*s)**3
    r=(1+(3*q+2*s)/7)**3
    for upper,g in [(Q(837,1000),Q(37,100)),(Q(895,1000),Q(3,10)),(Q(1),Q(1,5))]:
        # Clear pi^2, denominators, and one factor 1-z.
        for pi in [pi_lo,pi_hi]:
            f=(Q(8,5)*A-g*pi**2*r)*s*y**3*z**3*den + 3*B*pi*r*((1-s)**3-den*z**3)
            h=f/(1-z)
            assert h*(1-z)==f
            certify(f"shift {g}, {pi}",h,(Q(577,1000),upper),(0,1))


def errors():
    assert Q(837,1000)**2>Q(7,10) and Q(895,1000)**2>Q(8,10)
    assert Q(57735,10**5)**2<Q(1,3)
    assert Q(141422,10**5)**2>2
    for g,b,c,d,price in [(Q(37,100),Q(11,7),Q(28,17),Q(17,10),D),
                           (Q(3,10),Q(3,2),Q(8,5),Q(9,5),0)]:
        t=2*c-3
        k=Q(5,2)*d-4
        X = C*t/c+price*Q(8,3)*k/d
        F = g*(1-b/2)-Q(3,4)*X
        assert F>0
        T = F*(2-c)-C*(1-3*(1-c/2)+t/(2*c))-price*Q(4,3)*(Q(1,4)+k/d)
        assert T>0
        print("floor on H_F, H_T", F,T)
        if price:
            U = T*3*(1-d/2)-D*(1-4*(1-d/2)+k/d)
            assert U>0
            print("floor on H_P", U)
    target=Q(626674972,10**9)
    assert pi_hi**2/(2*V)<target
    print("density <",target)


if __name__=="__main__":
    pi_bounds()
    base_score()
    integrated()
    shifts()
    errors()
