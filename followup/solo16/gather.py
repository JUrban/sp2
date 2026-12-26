"""Screen extra layers, estimate prices and re-fit on a selected set of kernels."""
from pricing import HERE,load
from check_mid import Q,source,cap_data,vector_data
from assemble import reprice,LongPrices
from envelope import tighten
from layer_sign import signs
from pathlib import Path
import argparse
import json

def screen(rows):
    checked={}
    base=source()
    for row in rows:
        try:
            if 'layer' in row:
                q=row['layer']
                k0=row['scale'],tuple(row['a']),tuple(row.get('vector',[]))
                if k0 not in checked:
                    ref=row if 'cap' in row else base['weighted'][row['source']]
                    a=list(map(Q,row['a']))
                    k=ref['power']
                    p,f,c,t,N,A=cap_data(ref['cap'],k,Q(ref['self_shift']),Q(row['scale']),a)
                    p,f,*_=vector_data(row,ref['cap'],Q(row['scale']),a,p,f,c,t,N,A)
                    checked[k0]=a,p,f,k,t
                signs(q,*checked[k0])
            yield row
        except AssertionError as issue:
            print('omit',float(Q(q['B'])),str(issue)[:106],flush=True)

def write(w,path):
    path.write_text(json.dumps(w,separators=(',',':'),sort_keys=True)+'\n')

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    p.add_argument('inputs',type=Path,nargs='*')
    p.add_argument('--prices',type=Path,default=HERE/'mid-fine.json')
    p.add_argument('--base',type=Path,default=HERE/'layers.json')
    p.add_argument('--adjust',type=int,default=1)
    p.add_argument('--margin',type=float,default=2e-8)
    p.add_argument('--degree',type=int,default=121)
    p.add_argument('--rounds',type=int,default=2)
    a=p.parse_args()
    base=load(a.base)
    rows=base['caps']+list(screen(row for path in a.inputs for row in load(path)['caps']))
    prices=load(a.prices)
    for it in range(a.rounds):
        table=tighten(prices,rows)
        result=reprice(rows,LongPrices(table),margin=a.margin,d=a.degree,show=True,adjust=a.adjust)
        write(result,a.out)
        rows=result['caps']
