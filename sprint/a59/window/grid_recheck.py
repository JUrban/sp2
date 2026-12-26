"""Fresh Arb intervals for the 44 changed cap estimates."""
from pathlib import Path
from math import prod
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"a37/improve"))
from caps import classic,rows
from flint import arb as Q,ctx
ctx.prec=144
eps=Q("1.5e-7")
inc=Q(".00004")
m=Q(2*10**9)
n=2*m+1
z=Q(0).union(1/n)
shifts=[1]*4+[2]*4+[3]*16+[4]*2+[6]*8+[7]

def H(x):
    return (1+x)*(1+x).log()-x*x.log()

def old():
    w=1500
    assert (w+2)/n<Q("3.76e-7")
    assert 1+(w/eps).log()<m*eps
    vals=[]
    for X,E in classic:
        x=Q(X)
        u=1-Q(".3183")/x
        a=((1-u*u).rsqrt()-1)/2+Q("9e-7")
        v=a-Q("3.76e-7")
        assert 0<v<a<Q(".25") and H(a)<1
        g=2*(1-Q(5)/w**2)*(v*(1+v)).sqrt()/(1+2*a)
        vals.extend((g-u,1+x.log()+Q(E)+inc-2*H(a)))
    print("Gegenbauer minimum",min(y.lower() for y in vals).str(10))
    assert len(vals)==18 and all(y>eps for y in vals)

def new():
    w=800
    assert len(shifts)==len(rows)==35
    assert 3+3*Q(w).log()+72+(64/eps).log()<80*Q(10).log()
    assert 80*Q(10).log()+3*n.log()<m*eps
    assert (1+1/Q("5e-7")).log()<15
    vals=[]
    for (X,E,row),shift in zip(rows,shifts):
        r=len(row)//2
        a,b=list(map(Q,row[:r])),list(map(Q,row[r:]))
        a[0]+=Q("1e-6")*shift
        assert r<=3 and a[0]<Q(".25") and b[-1]-z>Q("5e-7")
        for i in range(r):
            assert a[i]-w*z>b[i]+4*z and H(a[i])<1 and H(b[i])<1
            if i:
                assert b[i-1]-z>a[i]+4*z and b[i-1]-z>2*b[i]
        # Magnitudes of residue factors. Evaluate each endpoint separately.
        top=[-r*z]
        bottom=[]
        for i,(v,u) in enumerate(zip(a,b),1):
            t=v-w*z
            y=u-z
            top+=[t-(i-1)*z,-1-t+(i+1)*z]
            bottom+=[y-i*z,-1-y+(i+1)*z]
        def residue(i):
            x=top[i]
            P=[abs(x-y).lower() for y in bottom]
            Qs=[abs(x-y).upper() for j,y in enumerate(top) if i!=j]
            assert all(y>0 for y in P) and all(abs(x-y)>0 for j,y in enumerate(top) if i!=j)
            return prod(P)/prod(Qs)
        rho=2*(1-Q(5)/w**2)*sum((residue(2*i+1)*residue(2*i+2)).sqrt() for i in range(r))
        x=Q(X)
        vals.extend((rho-1+Q(".3183")/x,1+x.log()+Q(E)+inc-2*sum(H(v)-H(u) for v,u in zip(a,b))))
    print("Orthogonal minimum",min(y.lower() for y in vals).str(10))
    assert all(y>eps for y in vals)

if __name__=="__main__":
    old()
    new()
