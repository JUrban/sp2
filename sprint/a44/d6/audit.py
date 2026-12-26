"""D6 replay. Use --full to include independent Li pair and triple tests."""
import argparse
import core,cliques6,counts,angular6,paircheck,li_pairs,li_triples,joint,lift
from core import Q,arb

def endpoint():
    core.check_endpoint()
    # Bounds in millionths throughout this comparison.
    target = Q(30905,10)
    assert min(4178-3*90,1475+4*1325-2*1200,1399+1727,
               1475+1727,986+2147,986+2300,
               Q(3655,10)+Q(21573,10)+Q(4987,10)+69)>=target
    v = arb.pi()**3/6
    C = core.R2**3*v-core.loss+target/10**6
    assert C>arb(Q(12911382644812513,10**15))
    assert v/C<arb(Q(400244723761343,10**15))
    assert v/C*Q(12499,12500)<arb(Q(400212704183442,10**15))
    print('tighter threshold',C,v/C,v/C*Q(12499,12500),flush=True)

    # Joint angular certificate. The 79 case uses disjoint payments
    # for the angular, clique and uniform charges.
    common = min(4178-270,1475+4*1325-2400,
                 Q(1399+4178,2)-90+1727,
                 1475+1325-1200+1933,1475+2*1325-1200+1727,
                 1399+2038,1475+2038,986+2454)
    for target,lower,ceil1,ceil2,last in [
            (3400,12911692144812513,400235129686405,400203110876030,
             365+2454+Q(4987,10)+69+3081*Q(8,1000)),
            (Q(34215,10),12911713644812513,400234463233018,400202444475960,
             Q(36556+245572+50283+6972,100)+3081*Q(9,1000))]:
        assert min(common,last)>target
        C = core.R2**3*v-core.loss+Q(target)/10**6
        assert C>arb(Q(lower,10**15))
        assert v/C<arb(Q(ceil1,10**15))
        assert v/C*Q(12499,12500)<arb(Q(ceil2,10**15))
        print('joint threshold',target,C,v/C,v/C*Q(12499,12500),flush=True)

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
    joint.verify()
    endpoint()
    lift.check()
    print('PASS', 'full D6' if full else 'using Li P,T')

if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--full',action='store_true')
    audit(parser.parse_args().full)
