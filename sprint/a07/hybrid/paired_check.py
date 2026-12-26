"""One B site and at most one effective A witness on each side."""
from narrow import *
from itertools import product

@lru_cache(1200)
def first(x,d):
    return np.array([4*t>=Q(x,U) for t in times(d,N)[1:]])
@cache
def legs(d):
    return np.array([t>=Q(1,3) for t in times(d,N)[:-1]])
def side(i,a,b,q):
    # Return a list of possible lower angle, lower spacing pairs.
    x,X=a;s,S=b;y,Y=q
    h=gmin(x,X,s,S,H[i])
    if not y:return [(h,0)]
    hq=gmin(y,Y,s,S,H[1])
    v=gmin(x,X,y,Y,sep(i,1))
    out=[(h,max(h+hq,v))]
    if i==5 and y<=U//2 and hq+v<=W5:
        out.append((max(h,hq+v),v))
    return out
def loss(i,d,x,s,y,h,u):
    if not y:return 0
    f=fu(x,d)
    m=np.where(legs(d),np.minimum(f,h-fl(s,d)),f)
    return charge(np.where(first(x,d),m+fu(y,d)-u,0),d)
def bound(i,a,b,c,p,q):
    x,X=a;s,S=b;t,T=c;y,Y=p;z,Z1=q
    d=R if i==4 else Z
    w=gmin(y,Y,z,Z1,U) if y and z else 0
    out=[]
    for (l,u),(h,v) in product(side(i,a,b,p),side(i,a,c,q)):
        K=budget(l+h,d)-cap(s,d)-cap(t,d)
        for a1,a2 in [(u,max(v,w-u)),(max(u,w-v),v)]:
            out.append(K-loss(i,d,x,s,y,l,a1)-loss(i,d,x,t,z,h,a2))
            if w<=u+v:break
    return min(out)
def ok(i,*args):
    return bound(i,*args)>=0
def verify(i):
    m,H0=[(3*U//2,S4),(V5,S5)][i-4]
    x=(L[i],m)
    s=(U,H0);p=(L[1],H0-U//4)
    for q in [(0,0),p]:
        n=check(lambda *args:ok(i,*args),x,s,s,p,q)
        print(i,1+bool(q[0]),n,flush=True)
if __name__=='__main__':
    verify(4);verify(5)
