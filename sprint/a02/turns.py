"""Interval proof that each short vertex contributes a turn over 72 degrees."""
from math import isqrt
from flint import fmpq as Q

def upper_sqrt(q):
    d=10**9
    result=Q(1+isqrt(int(q*d*d)),d)
    assert result**2>=q>=0
    return result

def turns(n,H):
    if not __debug__: raise RuntimeError("Enable assertions")
    h=n-1
    E=(n+1)**2*H-2*n*(n+1)
    assert 0<E<4
    s=upper_sqrt(1-Q(1,h))
    r=upper_sqrt((2-Q(4,h))/h**2)
    k=Q(309,1000)
    g=1-Q(2,h)
    w=Q(3,8) if n==5 else Q(31,100)
    assert (1+4*k)**2<5

    def visit(f,F,t,T,depth):
        # Lowercase and uppercase give lower and upper box endpoints.
        T=min(T,E-f)
        if T<t: return 0
        weighted=(2-Q(2,h)+f/h**2)*(1-w)**2+w*w+(4+t/(2*h))*w*(1-w)
        if weighted>H: return 0
        # Upper bound on Z, then on U, as in §2.
        dot=((1/(4-g*F)+1/(4+f))*(T*T/(4*h)+g*F*T/h)
             +(1/(4-g*F)-1/(4+F))*(s*T/2+r*F)**2)/4
        upper=Q(2,h)+T/(2*h)-f/h**2+dot
        base=2+Q(2,h)-F/h**2
        # Permit D anywhere between 0 and the upper box endpoint T.
        L=base+min(-(r*F)**2/(8-2*g*F),T/h-(s*s*T*T+r*r*F*F+4*F*T/h**2)/(8-2*g*F))
        if L>0:
            # Bound the sum of squared projection lengths in two ways.
            X=(upper_sqrt(E-f-t)+(n+1)*r*F*upper_sqrt(1/(8-2*g*F)))**2+2*dot
            X=min(X, (2/w*(upper_sqrt(H-weighted)+r*F*upper_sqrt(1/(8-2*g*F))))**2+2*dot)
            V=2*base+t/h-X
            if upper**2<k*k*L*max(L,V-L): return 1
        assert depth>0,(n,float(f),float(t),float(upper),float(L))
        if F-f>T-t:
            m=(f+F)/2
            return visit(f,m,t,T,depth-1)+visit(m,F,t,T,depth-1)
        m=(t+T)/2
        return visit(f,F,t,m,depth-1)+visit(f,F,m,T,depth-1)
    return visit(Q(0),E,Q(0),E,48)
if __name__=='__main__':
    for n,h in [(5,17345),(6,17800)]:
        print(n,turns(n,Q(h,10000)))
