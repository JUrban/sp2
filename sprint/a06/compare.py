"""Compare verified a06 bounds to pinned published intervals and formulas."""
import csv
from decimal import Decimal
import subprocess
from angles import HERE,a03,arb,ctx


def rows(path):
    with path.open() as f:
        return {int(r['dimension']): r for r in csv.DictReader(f)}


if __name__=='__main__':
    root=HERE.parents[1]
    new=rows(HERE/'certificates.csv')
    old=rows(HERE.parent/'a03'/'certificates.csv')
    ref=rows(root/'weighted'/'certificates.csv')
    dims=list(range(97,4097))
    assert list(new)==list(old)==list(ref)==dims
    ratios={n:Decimal(new[n]['upper'])/Decimal(old[n]['upper']) for n in dims}
    assert max(ratios.values())<1
    print('Printed ratio to a03, minimum and maximum')
    for op in [min,max]:
        n=op(dims,key=ratios.get)
        print(n,ratios[n])
    for q in ['.5','.25','.1','.01','.001','.0005','.0002','.0001']:
        misses=[n for n in dims if ratios[n]>=Decimal(q)]
        print('Ratio below',q,'starting at',max(misses,default=96)+1)
    hits=[n for n in dims if new[n]['multiplier']!='1']
    print('Nonconstant multipliers',len(hits),min(hits),max(hits))
    print('Largest multiplier degree',max(len(r['multiplier'].split())-1 for r in new.values()))
    limits=['.265','.25','.125','.025','.0025','.00025','.00005','.00003']
    last={q:96 for q in limits}
    for n in dims:
        k=int(ref[n]['degree'])
        ctx.prec=160+2*k
        s=a03.jacobi(n,k,0,arb(0),arb(ref[n]['left']),arb(ref[n]['right']))
        base=a03.angular(n,k,0,arb(0))*((1-s)/2)**(arb(n)/2)
        assert base>0
        x=arb(new[n]['upper'])/base
        for q in limits:
            if not x<arb(q):
                last[q]=n
        if n in [97,200,300,400,600,800,1024,1200,1600,2048,2500,3000,3500,4000,4096]:
            print('n',n,'upper',new[n]['upper'],'ratio to endpoint',x.str(12),'ratio to a03',ratios[n])
    for q in limits:
        print('Exact endpoint ratio below',q,'starting at',last[q]+1)
    assert last['.265']==96
    try:
        table=subprocess.check_output(['git','show','59c8f90:results.csv'],cwd=root,text=True)
    except (OSError,subprocess.CalledProcessError):
        print('Historical inventory unavailable')
    else:
        hist={int(r['dimension']):Decimal(r['density_strict_upper']) for r in csv.DictReader(table.splitlines())}
        wins=[n for n in dims if Decimal(new[n]['upper'])<hist[n]]
        print('Wins vs 59c8f90',len(wins),'first',min(wins),'last miss',max(set(dims)-set(wins)))
