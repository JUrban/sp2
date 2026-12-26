"""Refinement using the innermost shell's residual pair prices."""
if not __debug__:raise RuntimeError('Assertions required')
from common import *
from signed_verify import signed_data
from linear import intercept
from radial import floors
from verify import endpoint
import qcheck,triples
def pair_data():
    qs=qcheck.qs()
    assert 8*(1-Q(1,20))>breaks[4]**2
    for i,p in enumerate(qs):qcheck.check(i,p)
    gains,tau,old=signed_data('pair_kernel.json')
    def mod(s,t,A):
        H=old(s,t,A)
        if s==0:
            for j,k in enumerate(t):
                if k<6:
                    for m,c in enumerate(qs[k].coeffs()):
                        H[tuple(m*int(i==j) for i in range(3))]-=c/142
        return H
    return gains,tau,mod
def run():
    check_data()
    weights=floors()
    lines={b:intercept(b,weights) for b in (15,20,200)}
    gains,tau,mod=pair_data()
    for s in range(3):triples.check(s,tau,modifier=mod,degree=12)
    eps=Q(108,100000)
    for s in range(3):triples.check(s,eps,modifier=lambda s,t,A:A)
    low=min(lines[200]-200*n+eps*comb(n,3) for n in range(132))
    mid=min(max(C-b*n for b,C in lines.items())+gains[n] for n in range(132,171))
    high=eps*comb(171,3)
    print('low, middle, high',float(low),float(mid),float(high))
    assert min(low,mid,high)>875
    assert endpoint(875)<Q(316155283514309,10**15)
if __name__=='__main__':run()
