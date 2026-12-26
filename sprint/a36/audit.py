"""Cross-check angular derivatives, dimensions, and full harmonic expansions."""
from modal import A,ctx,setup,poly,full,expand,mass,unpack
from full import harmonic
from lower import fast_sum
from kernels import sumsq,comb
from pathlib import Path
import csv
if not __debug__: raise RuntimeError("Enable assertions")
HERE=Path(__file__).resolve().parent

def angular(n,k,s,ranges):
    ctx.prec=300+3*max(b+j for j,a,b in ranges)
    s=A(str(s))
    coeff,d,cost,integral=setup(n,k,s,ranges)
    p=full(n,k,coeff)
    assert p(1).overlaps(d*cost**2)
    assert mass(n,p).overlaps(integral)
    F=p*poly([-s,1])
    c=expand(n,F)
    assert c[0].overlaps(d*d*cost)
    assert all(x>0 for x in c)
    # Reconstruct the polynomial in monomials from all computed coefficients.
    q=poly([])
    for j,G in enumerate(harmonic(n,F.degree())):
        dim=comb(n+j-1,j)-(comb(n+j-3,j-2) if j>=2 else 0)
        q+=G*(c[j]*A(dim))
    assert all(q[j].overlaps(F[j]) for j in range(len(F)))
    # Compare local Taylor coefficients to direct polynomial differentiation.
    jets=[fast_sum(n,k,s,coeff,27)]
    if k<=6: jets.append(sumsq(n,k,s,coeff,27))
    fac=A(1)
    for j in range(28):
        actual=p(s)/fac
        assert actual.rel_accuracy_bits()>=64
        for other in jets:
            assert actual.overlaps(other[j]) and other[j].rel_accuracy_bits()>=64
        fac*=j+1
        p=p.derivative()
    print('PASS',n,'k',k,'degree',F.degree(),'Taylor calculations',len(jets)+1,flush=True)

if __name__=='__main__':
    for name in ('modal.csv','certificates.csv'):
        with (HERE/name).open() as f:
            for row in csv.DictReader(f):
                if int(row['dimension']) in (279,380,500,700,765,1000,1203,1350,3600,4096):
                    angular(*unpack(row))
