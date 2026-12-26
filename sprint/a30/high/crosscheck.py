"""Cross-check every coefficient returned by a56.verify via an exact recurrence."""
import argparse
import sys
from flint import fmpz_poly as P, fmpz, ctx, fmpq as Q
import check

sys.path.insert(0,str(check.A56))
import verify


def recurrence(n,z):
    # T_j=D_j L_j where D_j is the product of n+2i for 0<=i<j.
    tprev,t = P([]),P([1])
    g,h = P([z[0]]),P([z[0]])
    den = fmpz(1)
    for j,u in enumerate(z[1:]):
        r = n+2*j
        tprev,t = t,P([4*j+n,-2])*t-2*j*(r-2)*tprev
        den *= r
        term = t*u
        g = g*r+term
        h = h*r+term if j%2 else h*r-term
    return den,(g,h)


def compare(n):
    w,key = check.witness(n)
    z = w['laguerre']
    den,exact = recurrence(n,z)
    ctx.prec = max(768,3*len(z)+96)
    enclosures = verify.polynomials(n,z)
    for p,q in zip(exact,enclosures):
        assert p.degree()==q.degree()==len(z)-1
        for x,y in zip(p.coeffs(),q.coeffs()):
            assert y.lower().fmpq()*den<=x<=y.upper().fmpq()*den
    for start,name in [(Q(0),'fourier_cuts'),(Q(w['s0']),'physical_cuts')]:
        cuts = [start]+[Q(r) for r in w[name]]
        assert all(x<y for x,y in zip(cuts,cuts[1:]))
    return len(z)-1,key


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('dims',nargs='*',type=int)
    parser.add_argument('--rays',action='store_true',help='Also run a56.verify.replay')
    args = parser.parse_args()
    prior = check.baseline()
    for n in args.dims or check.dimensions():
        degree,digest = compare(n)
        if args.rays:
            row,leaves = verify.replay(n,prior[n])
            assert row['degree']==degree and row['sha256']==digest
            print(n,degree,leaves,digest,flush=True)
        else:
            print(n,degree,digest,flush=True)

