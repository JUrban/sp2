"""Directed proof and guarded outward rounding of weighted graph bounds."""
from decimal import Decimal,localcontext,ROUND_CEILING
from pathlib import Path
import csv,sys
from radial import bound,A
from time import perf_counter
HERE=Path(__file__).resolve().parent
HEAD=('dimension','k','s','rows','upper')
if not __debug__: raise RuntimeError("Enable assertions")

def out(x):
    with localcontext() as c:
        c.prec=14
        c.rounding=ROUND_CEILING
        y=+Decimal((x*(1+A('1e-16'))).str(23,radius=False))
    result=f'{y:.13E}'
    assert 0<x<A(result)
    return result

def unpack(row):
    return int(row['dimension']),int(row['k']),row['s'],[tuple(map(int,t.split(':'))) for t in row['rows'].split('|')]

def compute(n,k,s,ranges):
    return bound(n,k,s,ranges,M=27,T='11',prec=152+n//8)

def make(n):
    from sweep import candidate
    k=round(.0176*n-10.5)
    L=round(.080*n+5.33*k)
    depth=round(6.5+.00215*n)
    lower=round(27+.010*n)
    f,x=candidate(n,k,L,depth,3.54,lower,(3.5,4.4,5.5))
    assert x
    n,k,s,ranges=x
    x=compute(n,k,str(s),ranges)
    return [n,k,str(s),'|'.join(f'{j}:{a}:{b}' for j,a,b in ranges),out(x)]

def generate(lo,hi,path):
    start=perf_counter()
    with Path(path).open('w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(HEAD)
        for n in range(hi,lo-1,-1):
            row=make(n)
            w.writerow(row)
            f.flush()
            if n==hi or (n-hi)%20==0: print(n,row[-1],round(perf_counter()-start,1),flush=True)

def verify(file):
    start=perf_counter()
    with Path(file).open() as f:
        rows=list(csv.DictReader(f))
    seen=set()
    for i,row in enumerate(rows):
        n,k,s,ranges=unpack(row)
        x=compute(n,k,s,ranges)
        assert 0<x<A(row['upper']) and n not in seen
        seen.add(n)
        if i%100==0: print(n,row['upper'],round(perf_counter()-start,1),flush=True)
    print('PASS',len(seen),min(seen),max(seen))

if __name__=='__main__':
    if len(sys.argv)==4: generate(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3])
    else: verify(sys.argv[1] if len(sys.argv)>1 else HERE/'certificates.csv')
