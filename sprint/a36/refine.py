"""Refine supports in groups where the initial multiplier tests failed."""
from batch import *
from sweep import candidate
from itertools import product

def refine(n,count):
    k0=round(.0176*n-10.5)
    depth=round(6.5+.00215*n)
    lower=round(27+.010*n)
    for dk,gap in product((0,-1,-2,1),(1,-1,2,-2,4,-4)):
        k=k0+dk
        L=round(.080*n+5.33*k)+gap
        f,x=candidate(n,k,L,depth,3.54,lower,(3.5,4.4,5.5))
        if not x: continue
        for formula in ('wide','linear','mild'):
            try:
                result=list(values(*x,formula,count))
            except AssertionError: continue
            return form(*x,formula,[out(u) for dim,u in result])
    raise ValueError(n)

if __name__=='__main__':
    with open(sys.argv[1]) as f: rows=list(csv.DictReader(f))
    with open(sys.argv[2],'w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(HEAD)
        for row in rows:
            if row['formula']=='one':
                result=refine(int(row['dimension']),len(row['upper'].split()))
                print(result[0],result[-2],result[-1],flush=True)
                w.writerow(result)
            else:
                w.writerow(row.values())
