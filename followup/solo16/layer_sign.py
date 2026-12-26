"""Outer layer sign checks for the 16D harmonic extension."""
from flint import fmpq as Q, arb, arb_poly, ctx
from math import isqrt
from certificate import positive,gegen

def spherical(v):
    return sum(a*g/g(1) for a,g in zip(v,gegen(16,len(v)-1),strict=True))

def signs(data,a,p,f,k,T):
    B=Q(data['B'])
    assert T<B<2
    h=list(map(Q,data['mixed']))
    m=list(map(Q,data['outer']))
    assert len(h)==len(m)>1 and min(m)>=0
    for i,hi in enumerate(h):
        ai=1 if i==0 else (a[i-1] if i<=len(a) else Q(0))
        assert hi**2<=ai*m[i]
    R=spherical(h)
    E=spherical(m)
    c=1-1/(2*B)
    den=10**11
    u=Q(1+isqrt(int((B/(4*T)*den**2).floor())),den)
    assert Q(1,2)<u<c and 4*T*u**2>B
    positive(-E,Q(-1),c)
    positive(-R,Q(-1),u)
    positive(R.derivative(),Q(1,2),c)
    count=mixed(R,p,f,k,T,B)
    print("Layer PASS",float(T),float(B),"mixed boxes",count,flush=True)
    return B,h[0],sum(m)

def mixed(R,p,f,k,T,B):
    """Cover 1<=r<=s<=T with the full long-side interval T<=b<=B."""
    ctx.prec=300
    R,p,f=map(arb_poly,(R,p,f))
    def cosine(a,b,c):
        return arb(a+b-c)/(4*arb(a*b)).sqrt()
    def g(y):
        if y<Q(1,2):return arb(0)
        t=R(y)
        return arb(0) if t<0 else abs(t)
    stack=[(Q(1),T,Q(1),T,0)]
    count=0
    def negative(poly,depth):
        if poly[0]+sum(map(abs,poly.coeffs()[1:]))<0:return True
        if depth==0 or not (poly(-1)<0 and poly(0)<0 and poly(1)<0):return False
        return all(negative(poly(arb_poly([arb(i)/2,arb(1)/2])),depth-1) for i in (-1,1))
    while stack:
        l,r,u,s,d=stack.pop()
        if l>s:continue
        X,Y=cosine(l,u,B),cosine(r,s,T)
        D=1-(l**(-k)+u**(-k))/2
        V=arb_poly([(X+Y)/2,(Y-X)/2])
        P=(p-D*f)(V)
        bound=s**k*g(cosine(r,B,u))+r**k*g(cosine(s,B,l))
        if negative(P+bound,6):
            count+=1
        else:
            assert d<47,(float(l),float(u),P[0],bound)
            if r-l>s-u:
                m=(l+r)/2
                stack.extend([(l,m,u,s,d+1),(m,r,u,s,d+1)])
            else:
                m=(u+s)/2
                stack.extend([(l,r,u,m,d+1),(l,r,m,s,d+1)])
    return count
