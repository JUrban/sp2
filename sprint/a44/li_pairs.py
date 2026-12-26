"""Optional independent verification of the full condition (P) in D5."""
from paircheck import *

def li_pairs():
    pieces = list(zip(ends[:-1],(*ends[1:4],2*radius)))
    for (j,d),(k,e) in combinations_with_replacement(enumerate(pieces),2):
        limit = alpha(d[1],e[1])
        assert limit<1/radius
        negative = verify_box((d,e,(Q(-1),Q(0))),j,k,P(),Q(2))
        positive = verify_box((d,e,(Q(0),limit)),j,k,P(),Q(2))
        print('Li (P)',j,k,negative,positive,flush=True)
    print('Li (P) leaves',dict(all_stats))

if __name__=='__main__':
    li_pairs()
