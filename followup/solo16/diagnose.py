"""Evaluate radial slacks and marginal values numerically for search."""
from pricing import *
from certificate import X, approx

def fn(w,v):
    s=float(F(w['s0']))
    z=np.array(list(map(float,map(F,w['laguerre']))))
    return (lag(16,len(z)-1,s*v)@z)*np.exp(-.5*s*v)

def slack(w,cols,v):
    return sum(float(F(x))*c.eval(v) for x,c in zip(w['costs'],cols))-fn(w,v)

if __name__=="__main__":
    w=load(); cols=columns(w)
    z=[polynomial(row['cap'],True,Q(row['self_shift'])) for row in w['weighted']]
    x=np.arange(.5,-1.001,-.0125); x=np.sort(np.unique(np.round(np.r_[x,1-1.74546/2,1-1.428572/2,1-1.470589/2,1-1.333334/2],8)))[::-1]
    d=2*(1-x)
    scores=slack(w,cols,d)*7355**2/.733
    print('x d S(d) P1 P2 P3 F1 F2 F3')
    for i,(u,v,val) in enumerate(zip(x,d,scores)):
        pairs=[approx(p(dyad(u))) for p,_,f in z]
        fs=[approx(f(dyad(u))) for p,_,f in z]
        if i%4==0 or max(pairs)>-.01 or val<=.01: print(f"{u: .4f} {v:.4f} {val:.6f}",*['%.4f'%q for q in pairs+fs])
