"""Interval verification of weighted angular multiplier certificates."""
import csv
from flint import arb_poly
from angles import HERE, a03, arb, ctx, angle, mult


def positive(poly,a,b,depth=0):
    """Prove strict positivity using interval Taylor coefficients on dyadic parts."""
    Q=poly(arb_poly([(b+a)/2,(b-a)/2])).coeffs()
    if Q and Q[0] > sum(abs(c) for c in Q[1:]):
        return True
    if depth>=18 or not Q or Q[0]<0:
        return False
    return positive(poly,a,(a+b)/2,depth+1) and positive(poly,(a+b)/2,b,depth+1)


def multiply(n,F,coeffs):
    """Return expansion coefficients of the product with the angular multiplier."""
    H=[arb(0)]*len(F)
    for a in reversed(coeffs):
        H=mult(n,H)
        for j,c in enumerate(F):
            H[j]+=c*a
    return H[:len(F)+len(coeffs)-1]


def verify(row):
    n,k,u,s,sq,F = angle(row)
    assert 0 < s < arb(1)/2
    ctx.prec = 200
    D=arb(row['D'])
    T=int(row['T'])
    assert T>4
    a03.T=T
    assert a03.envelope(n,k,0,u,s,D)<0
    G=arb_poly([arb(c) for c in row['multiplier'].split()])
    assert G.degree()>=0 and G(s)>0 and G(1)>0
    if G.degree()>0:
        c=(1-s)/(n-1)
        C=1/(2*(n-1)*(1-arb(T)/(3*(n-1))))
        assert positive(G,arb(-1),s)
        assert positive(-G.derivative(),s-c*T*(1+C*T),s+c*D)
    H=multiply(n,F,G.coeffs())
    assert all(x>0 for x in H)
    bound=a03.density(n,k,0,u,s,D)*G(1)*F[0]/H[0]
    assert 0<bound<arb(row['upper'])
    return bound


if __name__=='__main__':
    with (HERE/'certificates.csv').open() as f:
        rows=list(csv.DictReader(f))
    assert [int(r['dimension']) for r in rows]==list(range(97,4097))
    for j,row in enumerate(rows):
        value=verify(row)
        if (j+1)%500==0:
            print(row['dimension'],'PASS',row['upper'],flush=True)
    print('PASS',len(rows),'strict upper bounds')
