"""Numerical degree search and rigorous outward rounding. Results are replayed by verify.py."""
from math import lgamma, log
from scipy.linalg import eigvalsh_tridiagonal
import numpy as np
from flint import arb, ctx
from decimal import Decimal as Dec,localcontext
from verify import largest_root,envelope,densities,check,HERE
import argparse, csv
from concurrent.futures import ProcessPoolExecutor

def guess(n,k):
    j=np.arange(k,dtype=float)
    m=2*j+n-2
    s=eigvalsh_tridiagonal(-(n-2)/(m*(m+2)),np.sqrt(j[1:]*(j[1:]+n-2))/m[1:],
                            select='i',select_range=(k-1,k-1),check_finite=False)[0]
    val=(lgamma(n+k)-lgamma(k+1)-lgamma(n)+log(1+k/(n+k-1))+n/2*log((1-s)/2))
    return val,k,s

def upper(x,places):
    with localcontext() as c:
        c.prec=40
        z=Dec(x.str(32,radius=False))
        step=Dec(10)**(z.adjusted()+1-places)
        w=z.quantize(step)+step
        while not x<arb(str(w)):
            w+=step
        return str(w)

def find(n):
    k0=round(n*.061+1)
    results=[guess(n,k) for k in range(max(k0-3,2),k0+4)]
    v,k,s=min(results)
    while True:
        candidates={a for _,a,_ in results}
        if k-1 not in candidates:results.append(guess(n,k-1))
        elif k+1 not in candidates:results.append(guess(n,k+1))
        else:break
        v,k,s=min(results)
    ctx.prec=160+2*k
    left,right=f'{s-2e-15:.17f}',f'{s+2e-15:.17f}'
    root=largest_root(n,k,arb(left),arb(right))
    a,b=2000,4000
    while b-a>1:
        j=(a+b)//2
        if envelope(n,k,root,arb(j)/1000)<0:a=j
        else:b=j
    D=f'{a/1000:.3f}'
    base,ratio,density=densities(n,k,root,arb(D))
    r=dict(dimension=n,degree=k,left=left,right=right,D=D,upper=upper(density,11),
           comparison=upper(base,11),ratio_upper=upper(ratio,7))
    check(r)
    return r

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--jobs',type=int,default=2)
    args=p.parse_args()
    with ProcessPoolExecutor(args.jobs) as pool, (HERE/'certificates.csv').open('w') as f:
        for i,r in enumerate(pool.map(find,range(97,4097),chunksize=12)):
            if not i:
                writer=csv.DictWriter(f,r.keys(),lineterminator='\n')
                writer.writeheader()
            writer.writerow(r)
            if not i%250:print(r,flush=True)
