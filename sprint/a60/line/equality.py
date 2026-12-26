"""Exact strict height tests for three banks at and near span 1/2."""
from itertools import permutations, combinations, combinations_with_replacement
assert __debug__
ROWS=[
    (0,0,0,0,1,1,1,1,1,1),
    (7,3,3,3,3,3,3,2,2,0),
    (2,2,2,5,2,2,5,2,2,2),
    (11,4,4,3,4,4,3,4,8,8),
    (3,1,1,2,1,1,2,1,3,3),
    (1,1,2,2,1,2,2,2,2,5),
    (2,2,4,4,2,4,4,1,1,6),
    (9,9,4,3,9,4,3,16,5,8),
]
E=list(combinations(range(5),2))
def relabel(p):
    return [E.index(tuple(sorted((p[i],p[j])))) for i,j in E]

WEAK=[
    (0,0,0,0,1,1,1,1,1,1),
    (0,1,1,1,1,1,1,1,1,4),
    (1,1,0,1,0,1,1,1,1,1),
    (1,1,1,0,1,1,3,1,2,2),
]
STRONG=[
    (0,0,0,0,1,1,1,1,1,1),
    (2,2,8,4,10,5,9,5,9,18),
    (1,1,0,2,0,1,2,1,2,2),
    (2,3,3,0,3,3,8,8,5,5),
    (1,1,1,1,1,1,1,1,1,3),
    (1,1,1,1,0,2,1,1,2,2),
]
cut=[4*int(i<2<=j) for i,j in E]
for rows in (ROWS,WEAK,STRONG):
    weights=sorted({tuple(row[k] for k in relabel(p)) for p in permutations(range(5)) for row in rows})
    assert max(map(sum,weights))<=72
    for w in weights:
        support={e for e,a in zip(E,w) if a}
        seen=set().union(*support)
        if len(seen)==4:
            assert len(support)==6
        else:
            assert len(seen)==5
            reachable={0}
            for _ in range(4):
                reachable.update(v for e in support if reachable.intersection(e) for v in e)
            assert reachable==seen
    print(len(weights),'weights, minimum margins in units 1/4')
    for v in combinations_with_replacement(range(3),3):
        if v[1]<1 or (rows is WEAK and v[0]>1):continue
        x=(0,*v,2)
        q=[c-(x[i]-x[j])**2 for c,(i,j) in zip(cut,E)]
        margin=min(sum(a*b for a,b in zip(w,q)) for w in weights)
        assert margin>=0 and (margin>=1 or v.count(1)<=1)
        print(x,margin)
