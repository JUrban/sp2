"""Small checks of data types and endpoints, without calling the solvers."""
from pathlib import Path
from fractions import Fraction as Q
import json
import csv
if not __debug__:
    raise RuntimeError("Enable assertions")
HERE = Path(__file__).resolve().parents[2] / "a35"
table = list(csv.DictReader((HERE / "results.csv").open()))
assert [int(row['dimension']) for row in table] == list(range(3000,65537))
singles=json.loads((HERE / 'radial.json').read_text())
single_info = {row['upper']:row['args'][:3] for row in singles}
for row in singles:
    assert type(row['T']) is int and row['T']>4 and type(row['D']) is str and 0<Q(row['D'])<4
    assert type(row['upper']) is str
for row in table:
    if row['source']=='radial':
        n,_,m=single_info[row['upper']]
        assert n==int(row['dimension']) and (m==0)==(n<14000)
for source in ('blocks','radial_blocks'):
    rows = [json.loads(i) for i in (HERE/(source+'.jsonl')).read_text().splitlines()]
    expected = rows[0]['lo']
    for row in rows:
        l,h=row['lo'],row['hi']
        n,k,m = row['args'][:3]
        assert all(type(u) is int for u in (n,k,m,l,h))
        assert l==expected and l<h and l<=n<=h
        expected=h+1
        assert (m==0 and h<14000) or (m>0 and l>=14000)
        if source=='blocks':
            assert len(row['proof'])==6 and all(type(x) is str for x in row['proof'])
            L,H=l-7,h-7
            M=Q(row['proof'][4])*L**2
            assert k>=2 and 0<2*M<L
            gamma=(L-2*M)/(L+2*M)
            assert max(M/(L+M),(2*M+1)/(L+2*M+1)-M/(2*(H+M)))<gamma
        else:
            assert type(row['T']) is int and row['T']>4 and type(row['D']) is str and 0<Q(row['D'])<4
            assert len(row['proof'])==8
            for x,y in row['proof']:
                assert type(x)==type(y)==str and Q(x)<Q(y)
            a,b,u,v,t0,t1,eta,M=[tuple(map(Q,r)) for r in row['proof']]
            assert 0<eta[0]<eta[1]<1 and M[0]>0
            assert 0<t0[0]<t0[1]<u[0]<u[1]<1
            assert 0<t1[0]<t1[1]<v[0]<v[1]<1
    print(source,len(rows),rows[0]['lo'],rows[-1]['hi'])
print("input checks passed for",len(table),"rows and",len(singles),"radial singletons")
