"""Reduce the table of long-edge costs after all angular fits are fixed."""
from check_mid import Q,cap_data,source,HERE
from pricing import load
from flint import fmpq_poly
import argparse
import json
from pathlib import Path

def get_polys(rows):
    base=source()
    polys={}
    for row in rows:
        ref=row if 'cap' in row else base['weighted'][row['source']]
        key=tuple(row['a']),row['scale'],ref['cap']['s0_hex']
        if key in polys:continue
        p=cap_data(ref['cap'],ref['power'],Q(ref['self_shift']),Q(row['scale']),list(map(Q,row['a'])))[0]
        polys[key]=p
    return list(polys.values())

def upper(p,l,u):
    q=p(fmpq_poly([(l+u)/2,(u-l)/2]))
    return q[0]+sum(map(abs,q.coeffs()[1:]))

def tighten(w,rows,sub=1):
    xs=list(map(Q,w['edges']))
    old=list(map(Q,w['fees']))
    g=get_polys(rows)
    new=[]
    edges=[xs[0]]
    for x,y,b in zip(xs[:-1],xs[1:],old):
        for j in range(sub):
            l=x+(y-x)*j/sub
            r=x+(y-x)*(j+1)/sub
            d=max(upper(p,1-r/2,1-l/2) for p in g)
            new.append(max(Q(0),min(b,Q((d*10**10).floor()+1,10**10))))
            edges.append(r)
    print('positive bins',sum(b>0 for b in old),'to',sum(b>0 for b in new),
          'total price factor',float(sum(new)/sum(old)/sub),flush=True)
    return dict(w,edges=list(map(str,edges)),fees=list(map(str,new)),caps=rows)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    p.add_argument('--base',type=Path,default=HERE/'layers.json')
    p.add_argument('--sub',type=int,default=1)
    args=p.parse_args()
    w=load(args.base)
    new=tighten(w,w['caps'],args.sub)
    args.out.write_text(json.dumps(new,separators=(',',':'))+'\n')
