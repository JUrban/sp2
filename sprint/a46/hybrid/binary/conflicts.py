"""Directed checks on an angular block for a negative triple."""
from common import *
from charge import Amax,extra,Rmax,ordinary
exception=Q(69,50)
M=64
first=Q(5,18)
step=(D*D-first)/M

@lru_cache(None)
def phi(x,t=D*D):
    return A(0) if x>=4*t else root(x/(4*t)).acos()

def empty(b,c):
    def predicate(x,y,u):
        return mingap(*x,*u,b)+mingap(*y,*u,c)>phi(x[0])+phi(y[0])
    return predicate

def incursion(x,a):
    return A(0).max(Amax-mingap(*x,O,T,a))

def budget(a,b,c):
    def predicate(x,y):
        gamma=mingap(*x,*y,c)
        if gamma>phi(x[0])+phi(y[0]):return True
        free=gamma-incursion(x,a)-incursion(y,b)
        if a==H: free-=A(1)/10
        if not free>0:return False
        loss=A(0)
        for k in range(1,M+1):
            t=first+k*step
            loss+=A(0).max(phi(x[0],t)+phi(y[0],t)-gamma)
        return step*loss<B*free
    return predicate

if __name__=="__main__":
    assert __debug__
    assert ordinary(exception)<Q(1,20)
    assert Q(399,1000)*2+gap(C,C,2)>phi(H)+phi(O)
    small=phi(T,H)
    large=phi(O,H)
    assert gap(C,C,H)>Q(59,100)
    assert small*2<Q(59,100)+2*(extra+Rmax)
    assert small+large<Q(59,100)+Q(11,20)+extra+Rmax
    for (a,b,c),(q,r) in triples().items():
        if a>b:continue
        ranges=[]
        for h0,h1,h2,integral in {(h(0,s),h(q,s),h(r,s),s==0) for s in range(128) if h(0,s)!=Q(1,4)}:
            if not H<=h0<=T:continue
            top=exception if integral and a==H else C
            ranges.append(prove(((a,C),(b,C),(h0,top)),empty(h1,h2)))
        for i in [a,b]:
            assert mingap(i,C,O,T,i)>Q(11,20)
            assert mingap(i,C,T,C,T-i)>extra+Rmax
            assert mingap(i,C,T,C,i)>extra+Rmax
        print(a,b,c,'empty block',len(ranges),sum(n for n,d in ranges),max(d for n,d in ranges))
        print('budget',prove(((a,C),(b,C)),budget(a,b,c)))
