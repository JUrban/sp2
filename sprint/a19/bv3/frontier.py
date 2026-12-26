"""Refit harmonic multipliers at several powers and keep active weighted caps."""
from weighted_fit import *
from fractions import Fraction


def choices(n,files,points,powers,margin):
    by_key={}
    for path in files:
        m=Shrink(json.loads(Path(path).read_text()))
        assert m.n==n
        for c in sorted(set(points)):
            if c>m.c: continue
            best=float('inf')
            for k in sorted(set(powers)):
                z=m.solve(c,power=k)
                t=margin*.96*z[0]/3
                n0=z@m.obj
                N=1+2*n0/(1-t+math.sqrt((1-t)**2+4*t*n0))
                print('trial',n,c,k,N,flush=True)
                if N>=best-.001: continue
                best=N
                key=c,k
                if key not in by_key or by_key[key][0]>N:
                    by_key[key]=(N,m,z)
    return [(c,k,*v) for (c,k),v in sorted(by_key.items())]


def optimize(n,files,points,powers,margin,amp=None):
    options=choices(n,files,points,powers,margin)
    caps=[(.5/(1-c),N,k) for c,k,N,m,z in options]
    w,est,gain=fit(n,caps,amp)
    active=[opt for opt,v in zip(options,w['costs']) if float(Fraction(v))>1e-7]
    print('expected',est,'gain',gain,'ppm','active',[(c,k) for c,k,*_ in active],flush=True)
    rows=[]
    with TemporaryDirectory(dir=HERE/'work') as tmp:
        exe=Path(tmp)/'bv3'
        exe.symlink_to(HERE/'bv3')
        for c,k,N,m,z in active:
            for frac in (.96,.8,.5,.1,.001):
                t=margin*frac*z[0]/3
                w=candidate(m,c,z,t)
                try:
                    T,N=cap(w,n,exe,k)
                    rows.append((T,N,k,w))
                    break
                except AssertionError as e:
                    print('retry',n,c,frac,k,str(e)[-200:],flush=True)
                    if str(e)=='triangle coefficients':
                        break
    if rows:
        promote(n,sorted(rows,key=lambda r:r[:3]),amp)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('n',type=int)
    p.add_argument('files',nargs='+')
    p.add_argument('--points',type=float,nargs='+',required=True)
    p.add_argument('--powers',type=int,nargs='+',default=list(range(8,21)))
    p.add_argument('--margin',type=float,default=5e-6)
    p.add_argument('--amp',type=float)
    optimize(**vars(p.parse_args()))
