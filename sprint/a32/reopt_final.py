"""Last D5 improvement. Run from the repository root with assertions on."""
import sys
from reopt import minimum, endpoint, check_graph
from reopt_angular import t, Q, d5, here, verify
from local_counts import Polynomial, M

# The only imported external checker is the a44 two-cap verifier.
sys.path.insert(0,str(d5.parent))
from paircheck import verify_box


def direct():
    cosines = (t(300),t(620))
    R3 = (t(2060),t(2140))
    R7 = (t(2250),t(2280))
    charge = Polynomial([Q(130,M)])
    assert 1-2/R7[1]**2 < cosines[1]
    for i,a,k in ((3,R3,0),(7,R7,2)):
        leaves = verify_box((a,R7,cosines),k,2,charge,Q(2))
        print('direct charge',130,'on rows',i,7,'leaves',leaves,flush=True)


def prove():
    check_graph()
    direct()
    free = {43:verify(d5/'free43.json',43,0,Q(45,10000)),
            44:verify(d5/'free44.json',44,0,t(4)),
            46:verify(d5/'free46.json',46,0,t(200))}
    first = {44:verify(here/'new44.json',44,1,t(17)),
             45:verify(here/'newfirst3.json',45,1,Q(18,10000))}
    wide = verify(here/'newwide2.json',45,2,Q(39,10000),510)
    both = verify(here/'both8.json',45,2,Q(109,100000))
    files = [here/(s+'.json') for s in ('larger','added','last')]
    g = minimum(files,first,wide,both,free46=free[46],free44=free[44],free43=free[43],
                direct_pairs=True)
    assert Q(56635306414621,10**10) < g < Q(56635306414622,10**10)
    crop = endpoint(Q(566353,100),504163666655735,504159633346401)
    assert crop > Q(1044063537706035,10**14)
    endpoint(g)


if __name__ == '__main__':
    prove()
