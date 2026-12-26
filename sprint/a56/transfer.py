"""Resample root families at fixed dimension-to-degree ratio, then transport to nearby dimensions."""
import argparse
import numpy as np
from scipy.interpolate import PchipInterpolator

from search import pilot, generate, previous


def split(p):
    pts = np.array(p['points'])
    return np.r_[p['s0'],np.sort(pts[pts>0])],np.sort(-pts[pts<0])


def predict(m, phase=0):
    """Extrapolate from (n,d)=(720,639),(900,799) to (4.5*m,4*m-1)."""
    a = split(pilot(720,639))
    b = split(pilot(900,799))
    w = (m-160)/40
    out = []
    for x,y in zip(a,b):
        length = round((1-w)*len(x)+w*len(y))
        t = np.linspace(0,1,length)
        u = PchipInterpolator(np.linspace(0,1,len(x)),x)(t)
        v = PchipInterpolator(np.linspace(0,1,len(y)),y)(t)
        out.append((1-w)*u+w*v+phase*(1-t))
    p,f = out
    return dict(dimension=round(4.5*m),s0=round(float(p[0]),6),
                points=np.r_[-f[::-1],p[1:]].tolist())


def transport(n, anchor, correction=0.648, shape=1.):
    """Estimate dimension-dependent displacements from three degree-639 pilots."""
    ref = [split(pilot(m,639)) for m in (400,560,720)]
    arrays = split(anchor)
    diff = n - anchor['dimension']
    stretch = anchor['dimension'] / 720
    u = diff / stretch / 160
    scale = (.65,correction)
    out = []
    for side,points in enumerate(arrays):
        a,b,c = (q[side] for q in ref)
        shift = stretch*(u*(c-b)+shape*u*(u+1)/2*(c-2*b+a))
        j = np.linspace(0,1,len(points))
        base = PchipInterpolator(np.linspace(0,1,len(c)),shift)(j)
        delta = scale[side]*diff - base[0]
        out.append(points + base + delta*(1-j))
    a,b = out
    return dict(dimension=n,s0=round(float(a[0]),6),points=np.r_[-b[::-1],a[1:]].tolist())


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('m', type=int)
    parser.add_argument('dims', nargs='+', type=int)
    parser.add_argument('--phase', type=float, default=0.)
    parser.add_argument('--precision', type=int, default=384)
    parser.add_argument('--bits', type=int, default=128)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    old = previous()
    anchor = predict(args.m, args.phase)
    for n in args.dims:
        trial = transport(n, anchor)
        try:
            generate(n,trial,dict(trial,dimension=n+1),old[n],args.write,args.bits,args.precision)
        except Exception as error:
            print('FAIL', n, type(error), str(error)[:160], flush=True)
