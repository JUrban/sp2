"""D6 replay. Use --full to include independent Li pair and triple tests."""
import argparse
import core,cliques6,counts,angular6,paircheck,li_pairs,li_triples
from core import Q,arb

def endpoint():
    core.check_endpoint()
    # Angular tolerance 0.00049. Bounds in millionths throughout this comparison.
    target = Q(29795,10)
    assert min(4178-3*90,1475+4*1325-2*1200,1399+1727,
               1475+1727,986+2147,986+2300,
               Q(3655,10)+Q(21478,10)+66922*cliques6.h/24)>target
    v = arb.pi()**3/6
    C = core.R2**3*v-core.loss+target/10**6
    assert C>arb(Q(12911271644812513,10**15))
    assert v/C<arb(Q(400248164720960,10**15))
    assert v/C*Q(12499,12500)<arb(Q(400216144867782,10**15))
    print('tighter threshold',C,v/C,v/C*Q(12499,12500),flush=True)

def audit(full=False):
    core.matrices()
    counts.li_diag()
    if full:
        li_pairs.li_pairs()
        paircheck.all_stats.clear()
        li_triples.derivatives()
        for j in range(3):
            li_triples.polynomial_sign(j)
            li_triples.geometric_sign(j)
    paircheck.new_payments()
    counts.check()
    cliques6.check()
    angular6.regular()
    angular6.witness_test()
    endpoint()
    print('PASS', 'full D6' if full else 'using Li P,T')

if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--full',action='store_true')
    audit(parser.parse_args().full)
