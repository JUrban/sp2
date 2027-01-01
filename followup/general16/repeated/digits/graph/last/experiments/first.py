from functools import lru_cache
from math import sin,pi,sqrt


def norm(q):
    if q==1:return 0
    return min(4,1/sin(pi/q))


def table(target):
    A={}
    @lru_cache(None)
    def need(beta,q):
        if q==1:return target
        if target>256/beta+2:return target
        m=1e5
        for r in range(2,q+1):
            x=need(beta,r-1)
            y=min(need(beta*r,q),256/(beta*r)+2)
            lo=x
            hi=1e4
            for _ in range(30):
                s=(lo+hi)/2
                t=norm(q)*((3+s/(s-x))/4 if x/s<.8 else sqrt(x/(s-x)))
                if s>2*t+y:hi=s
                else:lo=s
            if hi<m:A[beta,q]=(r,hi,x,y,(hi-y)/2);m=hi
        return m
    print(target,need(1,13))
    return A


if __name__=="__main__":
    for t in (8,9,10,11,12,13,14,15,16):A=table(t)
    for k in sorted(A):
        if k[0]==1 or k[1]==13:print(k,A[k][0],*(round(x,3) for x in A[k][1:]))
