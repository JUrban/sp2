"""Propose block certificates by numerical search. See blocks.py for verification."""
from blocks import HEAD,witness,bounds,output
from sweep import *
import warnings
warnings.filterwarnings('ignore',category=RuntimeWarning)


def shape(n,p=0):
    k=round(n*(.0181+p)-6)
    j=round(.0011*n*(k/n/.016)**1.55)
    h=round(4+.12*sqrt(n))
    start=max(0,j-h)
    depth=j+h
    width=round(3.9*n**(1/3))
    L=round(.071*n+5.79*k+11)
    slope=3.54
    return k,L,depth,slope,100000,(3.5,4.5),width,start


def choose(n):
    best=np.inf,None
    for p in (0,-.0017,-.003,-.004,.001):
        x=list(shape(n,p))
        try:
            if p:x[5]=(3.,)
            f,b=candidate(n,*x)
            if b and f<best[0]:best=f,b
            if b:break
        except (AssertionError,ValueError):
            pass
    if best[1] is None:raise ArithmeticError(n)
    return best[1]


def blocks(lo,hi):
    while lo<=hi:
        L=7 if lo<3300 else (11 if lo<4096 else round(.004*lo))
        right=min(hi,lo+L)
        if right>=hi-1:right=hi
        yield lo,right
        lo=right+1


def generate(lo,hi,path):
    with open(path,'w') as f:
        w=csv.DictWriter(f,HEAD,lineterminator='\n')
        w.writeheader()
        for l,h in blocks(lo,hi):
            start=time()
            n,k,t,ranges=choose((l+h)//2)
            row=witness(l,h,k,t,ranges)
            vals=dict(bounds(row,False))
            w.writerow(row)
            f.flush()
            print(l,h,k,t,len(ranges),output(vals[n]),round(-float(vals[n].log())/n/log(2),7),
                 round(time()-start,3),flush=True)
if __name__=='__main__':generate(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3])
