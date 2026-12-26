"""Directed bounds on short-side reservations and regrouped mixed corners."""
from common import *
from multiplicity import circum
Amax=Q(53,50)
Rmax=Q(36,125)
extra=Q(111,1000)

@lru_cache(None)
def cost(x,r):
    # x is squared distance, r square of endpoint radius.
    if x>=4*r:return A(0)
    a=(root(x/(4*r))).acos()
    return (D*D*a-root(x*(4*r-x))/4)/B

def ordinary(y):return cost(y,D*D)

def total(x,y,c):
    return 2*(cost(x,circum(x,y,c))+ordinary(y)+ordinary(c))

def check(delta):
    def predicate(x,y,c):
        lo,hi=x
        v,V=y
        u=c[0]
        return cost(lo,circum(lo,v,u))+ordinary(v)<gap(hi,V,u)+delta
    return predicate

if __name__=="__main__":
    assert __debug__ and circum(O,T,T)==Q(25,64)
    assert cost(O,circum(O,T,T))<Amax
    assert ordinary(T)<Rmax
    assert gap(C,C,H)>2*Rmax
    assert mingap(T,C,T,2,H)>Q(1,2)>Rmax+extra
    assert total(P,T,T)<pi and total(O,G,T)<pi
    print('Grouped corners verified')
    print('Long neighbor',prove(((O,T),(C,Q(2)),(T,T)),check(0)))
    print('Long opposite',prove(((O,T),(T,C),(F,F)),check(0)))
    print('Transferred opposite',prove(((O,T),(T,C),(C,C)),check(extra)))
