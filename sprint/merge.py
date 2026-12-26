"""Join the sprint witnesses, using exact decimal comparisons at every dimension."""
import csv
import json
from collections import Counter
from decimal import Decimal as D, localcontext, ROUND_FLOOR
from hashlib import sha256
from pathlib import Path
from argparse import ArgumentParser

if not __debug__:
    raise RuntimeError("Enable assertions")
HERE = Path(__file__).resolve().parent
BASE = HERE.parent / 'results.csv'
FIELDS = ['dimension','density_strict_upper','proof','witness','baseline_59c8f90','improvement_factor_floor']


def read(file,dim,val):
    data = {}
    with file.open() as f:
        for r in csv.DictReader(f):
            n=int(r[dim])
            assert n not in data and 0<D(r[val])<1
            data[n]=r[val]
    return data


def witness_path(path,n):
    if path=='a02/bv3':
        assert 9<=n<=12
        return f'{path}/joint/d{n}.json',f'{path}/JOINT.md'
    assert (9<=n<=12 and path=='a09/strong' or 13<=n<=16 and path=='a19/bv3'
            or 17<=n<=48 and n!=24 and path=='a06/bv3')
    return f'{path}/certificates/d{n}.json',f'{path}/README.md'


def refresh_neighbors():
    rows=[]
    for n in sorted(set(range(9,49))-{24}):
        sources=['a09/strong' if n<13 else 'a19/bv3' if n<17 else 'a06/bv3']
        if 9<=n<=12:
            sources.append('a02/bv3')
        options=[]
        for path in sources:
            filename,_=witness_path(path,n)
            w=json.loads((HERE/filename).read_text())
            assert w['n']==n and 0<D(w['upper'])<1
            options.append((n,w['upper'],path))
        rows.append(min(options,key=lambda row:D(row[1])))
    with (HERE/'neighbors.csv').open('w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['dimension','upper','source'])
        w.writerows(rows)


def candidates():
    # Published endpoints can lag live research. A subsequent, sharper
    # certificate is also sufficient evidence for the frozen value.
    with (HERE/'neighbors.csv').open() as f:
        seen=set()
        for r in csv.DictReader(f):
            n=int(r['dimension'])
            assert 9<=n<=48 and n not in seen and n!=24
            seen.add(n)
            path=r['source']
            filename,proof=witness_path(path,n)
            w=json.loads((HERE/filename).read_text())
            assert w['n']==n and 0<D(w['upper'])<=D(r['upper'])<1
            yield n,r['upper'],proof,filename
        assert seen==set(range(9,49))-{24}
    exact=read(HERE/'a30/high/verified.csv','dimension','reduced_upper')
    assert set(exact)==set(range(280,1261))
    for n in range(280,1261):
        yield n,exact[n],'a30/high/README.md',f'a56/certificates/d{n}.json + a30/high/verified.csv'
    high=read(HERE/'a36/high/bounds.csv','dimension','upper')
    for n in range(4097,12289):
        yield n,high[n],'a36/high/README.md','a36/high/certificates.csv'
    yield 5,'0.504160271717396','a45/reopt/FINAL.md','a44/audit.py + a44/d5/proof.py + a19/certify.py + a45/reopt/strong_angles.py + a45/reopt/lastangles.py + a45/reopt/final5650.py'
    yield 6,'0.400173342585461','a44/d6/refined/README.md','a44/d6/refined/proof.py + a19/certify.py'
    yield 7,'0.316145076917318','a32/local.md','a45/d7/localized_verify.py + a39/seven.py + a32/local_counts.py'
    for folder,filename,key,value,lo,hi in (
        ('a09','results','n','upper',9,48),
        ('a18','results','dimension','density_upper',49,279),
        ('a06','certificates','dimension','upper',97,4096),
        ('lead/paths','results','dimension','upper',2000,65536),
        ('a36','bounds','dimension','upper',279,4096),
    ):
        file=HERE/folder/(filename+'.csv')
        table=read(file,key,value)
        assert set(table)==set(range(lo,hi+1))-{8,24}
        for n,b in table.items():
            witness=f'{folder}/certificates/d{n}.json' if folder in ('a09','a18') else (
                f'{folder}/blocks.csv' if folder=='lead/paths' else f'{folder}/certificates.csv')
            if folder=='a36':
                witness='a36/modal.csv' if n<=1350 else 'a36/batches.csv'
            yield n,b,f'{folder}/README.md',witness
    with (HERE/'a35/results.csv').open() as f:
        rows=list(csv.DictReader(f))
        assert [int(r['dimension']) for r in rows]==list(range(3000,65537))
        for r in rows:
            file={'blocks':'blocks.jsonl','radial_blocks':'radial_blocks.jsonl',
                  'radial':'radial.json'}[r['source']]
            assert 0<D(r['upper'])<1
            yield int(r['dimension']),r['upper'],'a35/README.md','a35/'+file


def join():
    assert sha256(BASE.read_bytes()).hexdigest()=='3f45362463b81b45de6c32da9ff9c04d8f49b97b21d651d6ed8a97b161afbd54'
    original=read(BASE,'dimension','density_strict_upper')
    assert set(original)==set(range(5,4097))-{8,24}
    best={}
    for n,b,proof,witness in candidates():
        assert (HERE/proof).is_file()
        assert all((HERE/w).is_file() for w in witness.split(' + '))
        if n not in best or D(b)<D(best[n][0]):best[n]=(b,proof,witness)
    assert set(best)==set(range(5,65537))-{8,24}
    with localcontext() as c:
        c.prec=14
        c.rounding=ROUND_FLOOR
        for n in sorted(best):
            b,proof,witness=best[n]
            old=original.get(n,'')
            if old:
                assert D(b)<D(old), (n,b,old)
            yield n,b,proof,witness,old,(str(D(old)/D(b)) if old else '')


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true',help='Replace the published merged table')
    parser.add_argument('--refresh',action='store_true',help='Select newest small-dimensional witnesses before writing')
    args=parser.parse_args()
    if args.refresh:
        if not args.write:parser.error("--refresh requires --write")
        refresh_neighbors()
    file=HERE/'results.csv'
    rows=list(join())
    if args.write:
        with file.open('w') as f:
            w=csv.writer(f,lineterminator='\n')
            w.writerow(FIELDS)
            w.writerows(rows)
    with file.open() as f:
        assert list(csv.reader(f))==[FIELDS]+[list(map(str,row)) for row in rows]
    print('Selected proofs',dict(Counter(row[2] for row in rows)))
    for n,b,_,_,old,factor in rows:
        if n in (5,6,7,9,16,23,39,48,96,160,279,500,1000,2000,3000,4096,10000,30000,65536):
            print(n,b,factor)
    print('PASS',len(rows),'strict endpoints,',sum(bool(row[4]) for row in rows),'strict improvements vs 59c8f90')
if __name__=='__main__':main()

