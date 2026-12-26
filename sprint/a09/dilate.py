"""Refit the harmonic blocks under a change of shell radius and profile."""
from joint import *
from radial import fit as radial_fit, HERE, radial_check
from replay import angular
from decimal import Decimal as D
import argparse

def dilate(n,j=29,radius=1.,tail=1.,steep=1.,slant=0.,**kwargs):
    k=data(n)[0]
    A,H=[list(map(F,k[s])) for s in ('knots','phi')]
    r,t,s,q=map(F,[radius,tail,steep,slant])
    x=[r*(y if i<=j else A[j]+t*(y-A[j])) for i,y in enumerate(A)]
    y=[s*(h if i<=j else H[j]+t*(h-H[j]))+q*a for i,(h,a) in enumerate(zip(H,x))]
    assert x[-1]<1
    w=dict(n=n,split=j,knots=list(map(str,x)),phi=list(map(str,y)))
    X,Y,c=[np.array(list(map(float,v))) for v in kernel(w)]
    C,l,v=fit_joint(n,j,c,X,Y,**kwargs)
    w.update(gegenbauer=[str(F(i)) for i in C],between=[str(F(i)) for i in l],long=[str(F(i)) for i in v])
    return w

def promote(w,est):
    n=w['n']
    dest=HERE/f'certificates/d{n}.json'
    if est<float(ref.read(dest)['upper']):
        upper=radial_check(w)
        if upper<D(ref.read(dest)['upper']):
            model=angular(w)
            if upper<D(ref.read(dest)['upper']):
                dest.write_text(json.dumps(w,indent=2)+'\n')
                print(n,'saved',upper,model[-1],'boxes',flush=True)

def trial(n,**kwargs):
    then=time.time()
    try:
        w=dilate(n,**kwargs)
        r,est=radial_fit(n,w)
        old=ref.read(ROOT/f"bounds/certificates/d{n}.json")
        gain=(1-est/float(old['upper']))*1e6
        print(n,kwargs,'l0',round(float(F(w['between'][0])),3),'cost',round((sum(floats(w['gegenbauer']))/sum(floats(data(n)[0]['gegenbauer']))-1)*1e6,2),'gain',round(gain,4),'ppm',round(time.time()-then,2),'sec',flush=True)
        promote(r,est)
    except Exception as e: print(n,kwargs,repr(e),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('dims',type=int,nargs='+')
    p.add_argument('-j',type=int,default=29)
    p.add_argument('-m',type=float,default=.019)
    p.add_argument('--benefit',type=float,default=.0016)
    p.add_argument('--extra',type=int,default=3)
    p.add_argument('--radius',type=float,nargs='+',default=[1.])
    p.add_argument('--tail',type=float,nargs='+',default=[1.])
    p.add_argument('--steep',type=float,default=1.)
    p.add_argument('--slant',type=float,default=0.)
    args=vars(p.parse_args())
    radii=args.pop('radius'); tails=args.pop('tail')
    for n in args.pop('dims'):
        for radius in radii:
            for tail in tails:
                trial(n,radius=radius,tail=tail,**args)
