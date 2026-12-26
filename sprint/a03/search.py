"""Heuristic search for rigorous finite witnesses. Replay with verify.py."""
from math import floor,log
from decimal import Decimal
from concurrent.futures import ProcessPoolExecutor
import csv
import numpy as np
from scipy.linalg import eigvalsh_tridiagonal
from scipy.optimize import brentq, minimize_scalar
from verify import ctx,arb,angular,jacobi,density,envelope,check,HERE


def roots(n,k,b,u,all_roots=False):
    j = np.arange(k,dtype=float)
    d = 2*j+n-2+b
    a = -(n-2+b)*(1-b)/(d*(d+2))
    a[-1] -= u*k/(n+2*k-2)
    h = j*(j+n-2+b)/(d*d-b)
    opts = {} if all_roots else dict(select='i',select_range=(k-1,k-1))
    return eigvalsh_tridiagonal(a,np.sqrt(h[1:]),check_finite=False,**opts)


def guess(n,k,b,u):
    s = float(roots(n,k,b,u)[-1])
    U,S = arb(u),arb(s)
    f = lambda x: float(envelope(n,k,b,U,S,arb(x)))
    D = brentq(f,3,3.999999,xtol=1e-11)
    value = float(angular(n,k,b,U).log())+n/2*log((1-s)/2)-D*n/(2*(n-1))
    return value,k,b,u,s,D


def find(args):
    n,k0 = args
    ctx.prec = 100
    # Screen nearby degrees with a fixed trial coefficient.
    trial = 1-10/n
    start = min(guess(n,k,0,trial) for k in range(k0-2,k0+2))
    k = start[1]
    result = minimize_scalar(lambda u: guess(n,k,0,u)[0],
                             bounds=(.65,1.15),method='bounded',
                             options={'xatol':2e-6})
    us = f'{result.x:.7f}'
    _,k,b,_,s,D = guess(n,k,0,float(us))
    left,right = f'{s-3e-15:.17f}',f'{s+3e-15:.17f}'
    ctx.prec = 160+2*k
    U = arb(us)
    S = jacobi(n,k,b,U,arb(left),arb(right))
    i = floor(D*10**8)
    while True:
        ds = f'{i/1e8:.8f}'
        if envelope(n,k,b,U,S,arb(ds)) < 0:
            break
        i -= 1
    x = density(n,k,b,U,S,arb(ds))
    z = Decimal(x.str(25,radius=False))
    step = Decimal(10)**(z.adjusted()-11)
    upper = z.quantize(step)+step
    while not x < arb(str(upper)):
        upper += step
    row = dict(dimension=n,degree=k,parity=b,u=us,left=left,right=right,
               D=ds,upper=str(upper))
    check(row)
    return row


if __name__ == '__main__':
    with (HERE.parents[1]/'weighted'/'certificates.csv').open() as f:
        inputs = [(int(r['dimension']),int(r['degree'])) for r in csv.DictReader(f)]
    with ProcessPoolExecutor(3) as pool, (HERE/'certificates.csv').open('w') as f:
        for i,row in enumerate(pool.map(find,inputs,chunksize=8)):
            if not i:
                writer = csv.DictWriter(f,row.keys(),lineterminator='\n')
                writer.writeheader()
            writer.writerow(row)
            if not i%250:
                print(row,flush=True)
