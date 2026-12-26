"""Rigorous seven-dimensional density estimate with two-face block inequalities."""
from flint import fmpq as Q, arb as A
from functools import lru_cache
from transfers import bounds,next_radius as upper,S0,B0,C0,A0,integral
from certify import turns,density

H=Q(1804,1000)
J=Q(1825,1000)
P=500
PI=A.pi()
beta0=(A(3).sqrt()/2).atan()
G=Q(49,2)
PRICES=[
 (15500,1850),(15500,1850),(15050,1590),(12900,2290),(11135,2212),
 (10068,1999),(9270,1795),(8622,1601),(8073,1417),(7019,1828),
 (5944,2141),(5043,2364),(4273,2523),(3608,2633),(3028,2709),
 (2517,2757),(2066,2785),(1665,2796),(1307,2796),(986,2786),
 (694,2769),(427,2747),(181,2721),(0,2692),(0,2660),(0,2632),
 (0,2603),(0,2577)]

def prices(q,short):
    if not short: return 3040,3440
    i=int(500*(q-A0))
    t=500*(q-A0)-i
    return tuple(int((1-t)*u+t*v) for u,v in zip(PRICES[int(i)],PRICES[int(i)+1]))

def face(x,y,short,F,B,C,alpha,eta):
    # f = T-P = price - alpha*(c-c0) - eta*(b-b0).
    price=F-P+alpha*C+eta*B
    z_hi=upper(y) if short else upper(H)
    if not short and price<alpha*(upper(y)-C0)+eta*(upper(upper(y))-B0): return 0
    q=A(x).union(A(y))
    @lru_cache(None)
    def corner(z,r):
        b=B0+r*(upper(z)-B0)
        wc=A(z-b); wq=q-z
        w=(wc*wq).sqrt()
        beta=(wq/wc).sqrt().atan()
        u=b-B0; v=z-C0
        D=Q(1061,100)-Q(1182,10)*u
        K=148-1650*u
        L3=-Q(116,10)+357*v-9*u-1664*v*v
        L4=-Q(192,10)+580*v-165*u-1664*v*v
        cost=w*(price-alpha*v-eta*u)
        if short:
            target=(beta-PI/4)*K
            target=target.max(A(-D)).max(A(L3)).max(G*(beta0-beta)+max(-D,L4))
        else:
            target=(G*(PI-4*beta0-beta)+3*D-L4).max(A(2*D-L3))
        return cost-target

    def region(z0,z1,r0,r1,depth):
        margin=corner(z0,r0).min(corner(z0,r1)).min(corner(z1,r0)).min(corner(z1,r1))
        if not margin>0: return 0
        z=A(z0).union(A(z1)); r=A(r0).union(A(r1))
        # Bound X=z-b by independent interval bounds on z and b.
        t0=A(upper(z0)-B0); t1=A(upper(z1)-B0)
        X=A(z0-B0-r1*(upper(z1)-B0)).union(A(z1-B0-r0*(upper(z0)-B0)))
        Y=q-z
        Z=t0.union(t1)
        if X>0 and Y>0:
            w=(X*Y).sqrt()
            f=price-alpha*(z-C0)-eta*r*Z
            # Bound second derivatives along the two parameter lines.
            def err(dz,db,bdd):
                dx=dz-db
                dy=-dz
                l=(dx/X+dy/Y)/2
                d=(dy/Y-dx/X)/2
                dbeta=w*d/(X+Y)
                # First part of second derivative (affine b,z).
                h=abs(-w*(d*d*f+2*l*(alpha*dz+eta*db)))
                h+=148*abs((l+(dx+dy)/(X+Y))*dbeta)+3300*abs(db*dbeta)+3328*dz**2
                if bdd:
                    # Bound first derivative with respect to b.
                    h+=bdd*(abs(w*(f/(2*X)+eta))+148*w/(2*X*(X+Y))+1650+520)
                return h/8
            dz=z1-z0; dr=r1-r0
            ez=err(dz,r*4*dz/z**2,8*r1*dz**2/z0**3)
            er=err(0,Z*dr,0)
            if margin>ez+er: return 1
            by_z=ez.upper()>er.upper() if ez.is_finite() and er.is_finite() else dz>=dr*t1.mid()
        else: by_z=True
        if not depth: return 0
        if by_z:
            m=(z0+z1)/2
            left=region(z0,m,r0,r1,depth-1)
            right=region(m,z1,r0,r1,depth-1) if left else 0
        else:
            m=(r0+r1)/2
            left=region(z0,z1,r0,m,depth-1)
            right=region(z0,z1,m,r1,depth-1) if left else 0
        return left+right if left and right else 0
    return region(C0,z_hi,Q(0),Q(1),22)

def tail(x,y,val,depth=0):
    F,_,_=bounds(x,y)
    if F>=val: return 1
    assert depth<20,(x,y,float(F))
    m=(x+y)/2
    return tail(x,m,val,depth+1)+tail(m,y,val,depth+1)

def check(x,y,short,depth=0):
    F,B,C=bounds(x,y)
    m=(x+y)/2
    alpha,eta=prices(m,short)
    n=face(x,y,short,F,B,C,alpha,eta)
    if n: return 1,n
    assert depth<16,(float(x),float(y),short,float(F),float(B),float(C),alpha,eta)
    i,j=check(x,m,short,depth+1)
    k,l=check(m,y,short,depth+1)
    return i+k,j+l

def verify():
    boxes=turns(7,H)
    db=upper(upper(H))-B0
    assert 148-1650*db>0 and 1061-11820*db>0
    assert len(PRICES)==28 and all(alpha>=0 and eta>=0 for alpha,eta in PRICES)
    t=Q(193,100); val=980
    assert 10**6*integral(S0,B0,C0,t)>val>P
    long=tail(J,t,val)
    fixed=face(J,J,False,val,0,0,0,0)
    assert fixed
    print('Tail PASS',long,fixed,flush=True)
    total=0; cells=0
    for i in range(1750,1825):
        x=Q(i,1000); y=x+Q(1,1000)
        ni,nc=check(x,y,x<H)
        total+=ni; cells+=nc

    bound=density(Q(P,10**6))
    print('7D PASS',boxes,'turn boxes',total,'radial intervals',cells,'angular boxes')
    print('fraction',Q(P,10**6),'endpoint',bound,float(bound))
    return bound

if __name__=='__main__':
    assert __debug__
    assert verify()<Q(316305213356520,10**15)
