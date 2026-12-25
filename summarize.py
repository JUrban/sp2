"""Consolidate exact decimal endpoints. This checks inventory, not the proof inequalities."""
from pathlib import Path
from decimal import Decimal as D, localcontext
from hashlib import sha256
import csv,json,re,sys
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
    for family in ['high','beyond','far']:
        path=root/family/'results.json'
        for row in json.loads(path.read_text()):
            n=row['dimension']
            cert=f'{family}/certificates/d{n}.json'
            assert sha256((root/cert).read_bytes()).hexdigest()==row['sha256']
            yield n,row['density_upper'],row['cohn_zhao_upper' if family!='high' else 'previous_upper'],family,cert

def check_logs(rows):
    triangles=pairs=cap_count=0
    count_pattern=r'^PASS (d\S+\.json) +v < \S+ +count <= (\d+)$'
    for family in ['flags','bounds','high','beyond','far']:
        path=root/family/('current.log' if family=='flags' else 'replay.log')
        log=path.read_text()
        entries=re.findall(r'^ *(\d+)D PASS +(?:density +)?< +(\S+)',log,re.M)
        record={int(n):D(v) for n,v in entries}
        assert len(entries)==len(record)
        assert record=={n:D(new) for n,new,old,proof,witness in rows if proof==family}
        triangles+=sum(map(int,re.findall(r'(?:triangles=|triangle boxes |mixed=)(\d+)',log)))
        pairs+=sum(map(int,re.findall(r'(?:pairs=|pair intervals )(\d+)',log)))
        if family=='bounds':
            caps={name:int(x) for name,x in re.findall(count_pattern,log,re.M)}
            for n,listed in json.loads((root/'bounds/caps.json').read_text()).items():
                used=json.loads((root/f'bounds/certificates/d{n}.json').read_text())['extra']
                assert used==listed
                for item in listed:
                    name=item['file']
                    assert caps[name]==item['count']
                    assert sha256((root/'bounds/caps'/name).read_bytes()).hexdigest()==item['sha256']
                    cap_count+=1
    print(f'{len(rows)} replay endpoints matched, {cap_count} supplementary spherical certificates')
    print(f'{triangles} triangle regions and {pairs} pair intervals in dimensions 9 and higher')

def main():
    rows=list(read_rows())
    dims=[row[0] for row in rows]
    assert dims==sorted(set(dims))
    assert set(range(5,280))-{8,24}==set(dims)
    assert all(0<D(a)<D(b)<1 for n,a,b,*rest in rows)
    check_logs(rows)
    with localcontext() as ctx, (root/'results.csv').open('w',newline='') as stream:
        ctx.prec=50
        out=csv.writer(stream,lineterminator='\n')
        out.writerow(['dimension','density_strict_upper','benchmark','comparator','relative_decrease_ppm','proof_directory','witness'])
        changes={}
        for n,new,old,proof,witness in rows:
            gain=D(10**6)*(1-D(new)/D(old))
            if n<=96: changes[n]=gain
            label='Cohn-Zhao Appendix A' if n>96 else 'SpherePackings 2c4de71'
            out.writerow([n,new,old,label,f'{gain:.9g}',proof,witness])
    print(f'{len(dims)} strict decimal comparisons, largest dimension {max(dims)}')
    for n in sorted(changes,key=changes.get,reverse=True)[:6]:
        print(n,round(changes[n],5),'ppm')

if __name__=='__main__':
    if not __debug__: sys.exit('Enable assertions')
    main()
