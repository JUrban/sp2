"""Spot test by re-expanding the full polynomial directly after each sampled transform."""
from replay import read
from contract import *

def audit(row):
    args=unpack(row)
    n=args[0]
    slope=row["slope"]
    stride=int(row["stride"])
    count=len(row["upper"].split())
    s,p,F,v=angular(*args,row["formula"])
    assert all(x>0 for x in v)
    prec=ctx.prec
    end=(count-1)//stride
    for i in range(1,end+1):
        d=i*stride
        ctx.prec=196
        for j in range(d-stride,d,2): v=lower(n-j,v)
        v,m,K=contract(n-d,v,A(slope)*stride/n,132)
        assert all(x>0 for x in v)
        if i in (1,end//2,end):
            ctx.prec=prec
            lam=(-A(slope)*d/n).exp()
            direct=expand(n-d,F(poly([0,lam])))
            assert len(v)==len(direct)
            assert all(y>0 and y.overlaps(x) for x,y in zip(v,direct))
            print("PASS",n,n-d,len(v),min(x.rel_accuracy_bits() for x in v),flush=True)

if __name__=="__main__":
    rows=read(sys.argv[1])
    for i in map(int,sys.argv[2:]): audit(rows[i])
