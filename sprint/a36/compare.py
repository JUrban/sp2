"""Directed comparisons with previously printed upper bounds."""
from pathlib import Path
import csv,sys
from flint import arb as A,ctx
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[0]/'lead'/'paths'))
import blocks
if not __debug__: raise RuntimeError("Enable assertions")

def read(path):
    with path.open() as f:
        out={}
        for row in csv.DictReader(f):
            for j,u in enumerate(row['upper'].split()):
                n=int(row['dimension'])-j
                assert n not in out
                out[n]=u
        return out

def graph():
    result={}
    with (blocks.HERE/'blocks.csv').open() as f:
        for row in csv.DictReader(f):
            if int(row['first'])>4096: break
            for n,x in blocks.bounds(row,False):
                if n<=4096: result[n]=blocks.output(x)
    return result

def compare(new,old,dimensions,name):
    ratios={n:A(new[n])/A(old[n]) for n in dimensions}
    assert all(0<u<1 for u in ratios.values())
    worst=max(ratios,key=lambda n:float(ratios[n]))
    assert all(n==worst or u<ratios[worst] for n,u in ratios.items())
    print(name,len(ratios),'max at',worst,ratios[worst].str(8),flush=True)

def main():
    ctx.prec=120
    singleton=read(HERE/'modal.csv')
    groups=read(HERE/'batches.csv')
    assert set(singleton)==set(range(279,1351))
    assert set(groups)==set(range(1351,4097))
    main={**singleton,**groups}
    a06=read(HERE.parent/'a06'/'certificates.csv')
    lead=graph()
    pilot=read(HERE/'certificates.csv')
    for n in (279,350,500,750,1000,1250,1351,1500,2000,2500,3000,3500,4000,4096):
        print(n,main[n],(A(main[n])/A(a06[n])).str(7), (A(main[n])/A(lead[n])).str(7) if n in lead else '-')
    for lo in (279,500,750,1000,1351,2000,2500,3000,3500,4000):
        compare(main,a06,range(lo,4097),f'a06 from {lo}')
    compare(main,lead,range(2000,4097),'graph')
    compare(main,pilot,range(3600,4097),'pilot')
    compare(pilot,lead,range(3600,4097),'pilot vs graph')
    with (HERE/'bounds.csv').open('w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(('dimension','upper'))
        w.writerows(sorted(main.items()))

if __name__=='__main__': main()
