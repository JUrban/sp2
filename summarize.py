"""Consolidate exact decimal endpoints. This checks inventory, not the proof inequalities."""
from pathlib import Path
from decimal import Decimal as D, localcontext
from hashlib import sha256
import csv,json,sys
from flags.current import claims

root=Path(__file__).resolve().parent
def read_rows():
    for n, (new,previous) in claims.items():
        yield n,new,previous,'flags','flags/current.py'
    with (root/'bounds/results.csv').open() as stream:
        for row in csv.DictReader(stream):
            n=int(row['n'])
            path=f'bounds/certificates/d{n}.json'
            assert sha256((root/path).read_bytes()).hexdigest()==row['sha256']
            yield n,row['upper'],row['previous_upper'],'bounds',path
    for family in ['high','beyond']:
        path=root/family/'results.json'
        if family=='beyond' and not path.exists():
            continue
        for row in json.loads(path.read_text()):
            n=row['dimension']
            cert=f'{family}/certificates/d{n}.json'
            assert sha256((root/cert).read_bytes()).hexdigest()==row['sha256']
            yield n,row['density_upper'],row['cohn_zhao_upper' if family=='beyond' else 'previous_upper'],family,cert

def main():
    rows=list(read_rows())
    dims=[row[0] for row in rows]
    assert dims==sorted(set(dims))
    assert set(range(5,97))-{8,24}=={n for n in dims if n<=96}
    assert all(0<D(a)<D(b)<1 for n,a,b,*rest in rows)
    with localcontext() as ctx, (root/'results.csv').open('w',newline='') as stream:
        ctx.prec=50
        out=csv.writer(stream,lineterminator='\n')
        out.writerow(['dimension','density_strict_upper','benchmark','comparator','relative_decrease_ppm','proof_directory','witness'])
        changes={}
        for n,new,old,proof,witness in rows:
            gain=D(10**6)*(1-D(new)/D(old))
            if proof!='beyond': changes[n]=gain
            label='Cohn-Zhao example' if proof=='beyond' else 'SpherePackings 2c4de71'
            out.writerow([n,new,old,label,f'{gain:.9g}',proof,witness])
    print(f'{len(dims)} strict decimal comparisons, largest dimension {max(dims)}')
    for n in sorted(changes,key=changes.get,reverse=True)[:6]:
        print(n,round(changes[n],5),'ppm')

if __name__=='__main__':
    if not __debug__: sys.exit('Enable assertions')
    main()
