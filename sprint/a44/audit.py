"""Recompute the D5 Li signs, a31's baseline and refined inequalities, and the extra radial gain."""
import argparse
import core,counts,cliques,paircheck,refined,sharp
import li_pairs,li_triples

def check(quick=False):
    core.matrices()
    counts.check_d()
    if not quick:
        li_pairs.li_pairs()
        paircheck.all_stats.clear()
        for j in range(3):
            li_triples.polynomial_sign(j)
            li_triples.geometric_sign(j)
    counts.check_tangents()
    counts.check_angle()
    cliques.projections()
    cliques.integral()
    cliques.accounting()
    paircheck.new_payments()
    core.check_endpoint()
    refined.new_marks()
    refined.frame()
    refined.volumes()
    refined.new_pairs()
    sharp.improve()
    print('PASS', 'using external Li P,T' if quick else 'including independent Li D,P,T')

if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--quick', action='store_true',help='Assume Li’s pair and triple inequalities as external inputs.')
    check(parser.parse_args().quick)
