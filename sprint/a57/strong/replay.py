"""Directed interval checks. Run with assertions enabled."""
from ranges import trial,values,R
from endpoints import small,large
import sys
limits=[R("2.8375"),R("2.86"),R("2.90")]

# Lower endpoint, profile index, maximum step in parts per million,
# whether to add the longitudinal perturbation.
spans=[
    (65537,0,8000,False),
    (110000,1,10000,False),
    (225000,1,6000,True),
    (270000,1,2800,True),
    (285000,1,1300,True),
    (293000,2,900,True),
    (305000,2,1400,True),
    (325000,2,2000,True),
    (360000,3,3000,True),
    (460000,4,3750,True),
    (725000,5,5000,True),
    (1500000,6,5500,True),
    (2400000,6,3500,True),
    (2800000,6,2250,True),
    (3000000,6,1300,True),
    (3125000,7,1300,True),
    (3300000,7,2300,True),
    (3500000,7,4000,True),
    (3800000,8,6500,True),
    (5000000,8,17000,False),
    (10000000,9,35000,False),
]
def middle():
    starts=[n for n,*_ in spans]+[100000000]
    assert starts[0]==65537
    for (a,k,ppm,wall),b in zip(spans,starts[1:]):
        assert a<b
        def blocks(i,j):
            x=trial(k,i,j,wall)
            v=values(i,x)
            if all(y<t for y,t in zip(v,limits)):
                yield i,v
            else:
                assert j>i,(i,j,v)
                h=(i+j)//2
                yield from blocks(i,h)
                yield from blocks(h+1,j)
        def run():
            i=a
            while i<b:
                j=min(b-1,i+ppm*i//10**6)
                yield from blocks(i,j)
                i=j+1
        yield a,b-1,run()

def test(a,b,data):
    u=[(0,0)]*3
    count=0
    for n,v in data:
        count+=1
        for i,x in enumerate(v):
            assert x<limits[i],(n,i,x)
            u[i]=max(u[i],(float(x.upper()),n))
    print(a,b,count,"maxima",*(f"{y:.9f}@{n}" for y,n in u),flush=True)

if __name__=="__main__":
    if "--middle" not in sys.argv:
        test(1,65536,((n,values(n,b)) for n,b in small()))
    if "--ends" not in sys.argv:
        for a,b,data in middle():test(a,b,data)
    if "--middle" not in sys.argv:
        for n,end,c,b,gap in large():
            assert 6*n*gap>=1
            test(n,end,((x,values(x,c+(x*gap+b)/R(x).root(3))) for x in [n,end]))
