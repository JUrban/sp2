"""Extend the outer interval, keeping the preceding slope."""
from angular import *
from replay import kernel

def profile(n,j,length=1.1,slope=1):
    k,_,_=data(n)
    X,Y=[list(map(F,k[s])) for s in ('knots','phi')]
    end=F(min(.999,float(X[-1])*length))
    assert end>X[j]
    m=(Y[j]-Y[j-1])/(X[j]-X[j-1])*F(slope)
    return dict(knots=list(map(str,X[:j+1]+[end])),phi=list(map(str,Y[:j+1]+[Y[j]+m*(end-X[j])])))

def extend(n,j=25,length=1.1,slope=1,**kwargs):
    r=dict(n=n,split=j,**profile(n,j,length,slope))
    X,Y,c=[np.array(list(map(float,v))) for v in kernel(r)]
    l,v=fit(n,j,c,X,Y,**kwargs)
    r.update(between=[str(F(i)) for i in l],long=[str(F(i)) for i in v])
    return r

if __name__=="__main__":
    for n in map(int,sys.argv[1:]):
        for j in (20,25,29):
            t=time.time()
            try:
                r=extend(n,j)
                X,Y,c=kernel(r)
                print(n,j,'l0',float(F(r['between'][0])),'b',sum(floats(r['long']))/float(sum(c)),'sec',time.time()-t,flush=True)
                ctx.prec=192
                P=ref.base.angular(n,c)
                print(n,j,'boxes',ref.independent(n,c,P,X,Y,j,r)[0],'sec',time.time()-t,flush=True)
            except Exception as e: print(n,j,repr(e),flush=True)
