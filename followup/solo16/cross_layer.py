"""Independent rational checks of mixed and outer harmonic layers."""
from math import comb,isqrt
from flint import fmpq as Q, fmpq_poly, fmpz_poly
import independent as sphere

def upper(q):
    u=2**44
    return Q(isqrt(int((q*u*u).floor()))+1,u)

def cos2(a,b,d):
    assert a+b>d
    return (a+b-d)**2/(4*a*b)

def check(q,short,p,f,k,T):
    m,h=list(map(Q,q['outer'])),list(map(Q,q['mixed']))
    B=Q(q['B'])
    assert T<B<2 and min(m)>=0 and len(m)==len(h)
    a=[Q(1)]+short+[Q(0)]*len(m)
    assert all(a[j]*y>=h[j]*h[j] for j,y in enumerate(m))
    def angular(w):
        return sum(t*sphere.gegen(16,j,sphere.X)/comb(13+j,j) for j,t in enumerate(w))
    E,R=angular(m),angular(h)
    c=1-Q(1,2)/B
    half=Q(1,2)
    sphere.strictly_positive(-E,Q(-1),c)
    sphere.strictly_positive(-R,Q(-1),upper(B/T)/2)
    sphere.strictly_positive(R.derivative(),half,c)
    def positive(y):
        return max(Q(0),R(min(y,c))) if y>half else Q(0)
    # A finite Descartes test is sufficient. Split the triangle box if it fails.
    Y=fmpz_poly([1,1])
    def covers(poly,it):
        coeff=poly.coeffs()
        if coeff[0]<=0 or coeff[-1]<=0:return False
        if min(coeff)>=0:return True
        if it==0:return False
        return covers(poly(Y),it-1) and covers(fmpz_poly(coeff[::-1])(Y),it-1)
    def proof(a,d,u,v):
        c1=upper(cos2(a,u,B))-Q(1,2**44)
        c2=upper(cos2(d,v,T))
        const=v**k*positive(upper(cos2(d,B,u)))+d**k*positive(upper(cos2(v,B,a)))
        diff=f*(1-(1/a**k+1/u**k)/2)-p-const
        if diff(c1)<=0 or diff(c2)<=0:return False
        z=diff(fmpq_poly([c1,c2-c1])).numer()
        return covers(fmpz_poly(z.coeffs()[::-1])(Y),4)
    stack=[(Q(1),T,Q(1),T,0)]
    count=0
    while stack:
        a,d,u,v,i=stack.pop()
        if u>d:continue
        if proof(a,d,u,v):count+=1
        else:
            assert i<29,(a,d,u,v)
            s=(a+d)/2
            t=(u+v)/2
            for l,r in [(a,s),(s,d)]:
                stack.extend([(l,r,u,t,i+1),(l,r,t,v,i+1)])
    print("Rational layer PASS",float(B),count,flush=True)
    return B,h[0],E(1)
