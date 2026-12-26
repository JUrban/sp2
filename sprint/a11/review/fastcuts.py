"""Small alternative to the independent flow checks."""
from collections import Counter
from itertools import combinations
from faces import Graph
from seven import cuts


def check(n,B):
    s=Graph(n)
    counts=Counter()
    for i,j,k in combinations(range(1,len(s.I)),3):
        F={0,i,j,k}
        W=s.C[0]|s.C[i]|s.C[j]|s.C[k]
        if len(W)>B+4:continue
        counts[len(W)]+=1
        if n==6:
            assert len(W) in (41,43)
            assert all(len(s.C[j]-W)>=45-len(W) for j in s.I-F)
        else:
            assert len(W)==66
            assert sum(len(s.A[j]-W)<7 for j in s.I-F)<=4
            assert sum(len(s.C[j]-W)<=5 for j in s.I-F)<=1
    print(n,'quadruples by size',sorted(counts.items()))
    print('Cap',B)
    cuts(s,5,B)
    if n==7:
        print('Cap',69)
        cuts(s)
        print('Cap',71)
        cuts(s,7,71)


if __name__=='__main__':
    check(6,39)
    check(7,64)
