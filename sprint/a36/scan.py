"""Find useful supports. Scores here are provisional."""
from kernels import A
from sweep import candidate,loadtable
from scipy.optimize import minimize_scalar
import sys,time

def best(n,k,dense=False):
    depth=min(k,round(5+.15*n**.5+.0012*n*(k/n/.016)**1.55))
    width=round(2.4*n**(1/3))
    LL=round(.073*n+5.78*k+3)
    samples=(3.5,)
    def trial(L,samples=samples):
        return candidate(n,k,round(L),depth,3.54,100000,samples,width,0)
    inc=round(.013*n)
    v=minimize_scalar(lambda L:trial(L)[0],bounds=(LL-inc,LL+inc),method='bounded',options={'xatol':3})
    L=round(v.x)
    return min((trial(z,(3.,4.5,6.)) for z in range(L-1,L+2))) if dense else trial(L,(3.4,4.7,6.))

if __name__=='__main__':
    B=loadtable()
    for n in map(int,sys.argv[1:]):
        start=time.perf_counter()
        c=(1e9,None)
        for k in sorted(set(round(p*n/1000) for p in (4,6,8,10,12,14,16,18,20,22))):
            a,x=best(n,k)
            if x:
                c=min(c,(a,x))
                print(n,k,x[3][0][-1],round(a-B[n],5),flush=True)
        a,x=c
        print('best',round(a-B[n],5),x,'elapsed',time.perf_counter()-start)
