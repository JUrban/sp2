"""Independent monomial-basis checks for selected finite witnesses."""

import csv
from flint import arb,arb_poly,ctx
from angles import HERE,angle
from verify import multiply


def gegen(n,m):
    """C_j^{n/2}, generated as power-series polynomials."""
    t=arb_poly([0,1])
    out=[arb_poly([1]),t*n]
    for j in range(1,m):
        out.append((t*(n+2*j)*out[-1]-(n+j-1)*out[-2])*(arb(1)/(j+1)))
    return out


def audit(row):
    n,k,u,s,sq,F=angle(row)
    ctx.prec=1000+22*k
    u=arb(row["u"])
    G=arb_poly([arb(c) for c in row['multiplier'].split()])
    R0=gegen(n,k)
    R=R0[k]+(1+u)*R0[k-1]+u*R0[k-2]
    y=s.mid()
    for _ in range(7):
        y=(y-R(y)/R.derivative()(y)).mid()
    delta=arb(2)**(-(600+17*k))
    assert R(y-delta)<0<R(y+delta)
    assert all((R0[j]+R0[j-1])(y-delta)>0 for j in range(1,k))
    narrow=(y-delta).union(y+delta)
    assert s.overlaps(narrow)
    s=narrow
    # Synthetic division in monomials, followed by multiplication.
    a=R.coeffs()
    for j in range(k-1,-1,-1):
        a[j]+=s*a[j+1]
    assert a[0].contains(0)
    base=R*arb_poly(a[1:])
    power=G*base
    H=gegen(n-2,power.degree())
    X=multiply(n,F,G.coeffs())
    # Remove the leading monomial successively.
    for j in range(power.degree(),-1,-1):
        h=H[j]*(arb(n-2+2*j)/(n-2))
        b=power[j]/h[j]
        assert b.overlaps(X[j]),(n,j)
        assert b>0,(n,j)
        power-=b*h
    assert all(x.contains(0) for x in power.coeffs())
    # Direct moment formula for the spherical constant coefficient.
    y=(G*base).coeffs()[::2]
    val=y[-1]
    for j in range(len(y)-2,-1,-1):
        val=y[j]+val*(2*j+1)/(n+2*j)
    assert val.overlaps(X[0])
    D=arb(row['D'])
    upper=G(1)*base(1)/val*((1-s)/2)**(arb(n)/2)*2*(-D*n/(2*n-2)).exp()
    assert 0<upper<arb(row['upper'])
    print(n,k,G.degree(),upper.str(14),'PASS',flush=True)


if __name__=='__main__':
    samples={97,159,201,300,500,700,1000,1234,1650,2000,2300,2700,3000,3500,4000,4096}
    with (HERE/'certificates.csv').open() as f:
        rows=[r for r in csv.DictReader(f) if int(r['dimension']) in samples]
    for row in rows:
        audit(row)
    assert len(rows)==len(samples)
