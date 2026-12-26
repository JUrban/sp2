"""Exact finite witness of ordinary cell area below .4977."""
from fractions import Fraction as F
from itertools import combinations

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))
def sub(a,b):
    return tuple(x-y for x,y in zip(a,b))
def d7sq(a):
    n=list(map(round,a))
    b=sub(a,n)
    return dot(b,b)+(1-2*max(map(abs,b)))*(sum(n)%2)

b,u,v,a=map(F,('0.047','0.3055','0.9742','0.26278'))
z=(0,)*7
o=(1,)+(0,)*6
w=(F(1,2),)*7
sites=[
    ((0,0),z),
    ((F(1,2),b),w),
    ((-F(1,2),b),sub(w,o)),
    ((0,1),o),
    ((u,-v),sub(o,(-a,)*7)),
    ((-u,-v),sub(o,(a,)*7))
]
for (x,p),(y,q) in combinations(sites,2):
    dist=dot(sub(x,y),sub(x,y))+d7sq(sub(p,q))
    assert dist>=2

# Pentagonal cell with vertical symmetry. At the top, side transition,
# and bottom, the heights and half-widths are (.5,h-b),(-y,x),(-X/(2v),0).
h=F(1,4)+b*b
X=u*u+v*v
x=(h+b*X/v)/(1+2*b*u/v)
y=(X/2-u*x)/v
assert h-b>0 and F(1,2)>-y>-X/(2*v)
area=(h-b+x)*(F(1,2)+y)+x*x*u/v
print(area,float(area))
assert area<F('0.4977')
