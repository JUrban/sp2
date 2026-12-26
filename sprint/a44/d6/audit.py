"""D6 replay. Use --full to include independent Li pair and triple tests."""
import argparse
import core,counts,angular6,paircheck,li_pairs,li_triples
from core import Q,arb

def endpoint():
    core.check_endpoint()
    # Angular tolerance 0.00049. Bounds in millionths throughout this comparison.
    target = Q(25133,10)
    assert min(1475+1325,986+2300,1475+2038,Q(3655,10)+Q(21478,10),
               986+Q(21478,10))>=target
    v = arb.pi()**3/6
    C = core.R2**3*v-core.loss+target/10**6
    assert C>arb(Q(12910805444812513,10**15))
    assert v/C<arb(Q(400262617397456,10**15))
    assert v/C*Q(12499,12500)<arb(Q(400230596388064,10**15))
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
    angular6.regular()
    angular6.witness_test()
    endpoint()
    print('PASS', 'full D6' if full else 'using Li P,T')

if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--full',action='store_true')
    audit(parser.parse_args().full)
