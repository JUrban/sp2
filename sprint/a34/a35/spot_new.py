"""Recompute the logarithmic Rayleigh chord using unfloored cofactor weights."""
from direct import *


def spot(row, off):
    n,k,m=row['args'][:3]
    assert m>0
    _,v,_,_=trial(row)
    lo,hi=row['lo'],row['hi']
    x=lo+off if off>=0 else hi+1+off
    assert lo<x<hi
    ctx.prec=250
    hv=dot(v,v)
    u=graph(x,k,m)
    actual=dot(v,u(v)[0])/hv
    p=cost(x,k,m,v)
    alpha=A(x-lo)/(hi-lo)
    beta=(A(x-7)/(lo-7)).log()/(A(hi-7)/(lo-7)).log()
    # Endpoint values here are deliberately the HIGH ends of the boxes.
    # This stricter check is a spot test at interior points with margin.
    c0,c1,z0,z1,s0,s1,eta,M=[A(high) for _,high in row['proof']]
    chord=((1-beta)*(A(lo-7)/(x-7)).sqrt()*z0+beta*(A(hi-7)/(x-7)).sqrt()*z1)
    affine=(1-eta)*((1-alpha)*z0+alpha*z1)
    gap=actual-chord
    assert gap>0 and actual>affine and p.log()<(1-beta)*c0+beta*c1
    print("sample",x,"m",m,"vertices",len(v),"Rayleigh minus chord",gap.str(8),flush=True)


if __name__=="__main__":
    rows=[json.loads(line) for line in (HERE/"radial_blocks.jsonl").read_text().splitlines()]
    for row in (next(row for row in rows if row['args'][2]==1),rows[-1]):
        spot(row,(row['hi']-row['lo'])//2)
