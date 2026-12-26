"""Generate candidate certificates. Use intervals.py for rigorous replay."""
from intervals import *
import math
plans=[
 [(65537,0,3200),(110000,1,4200),(225000,1,2500),(270000,1,1500),(285000,1,600),(293000,12,370),(305000,2,800),(325000,2,1750),(360000,3,2000)],
 [(460000,4,2300),(725000,5,3200),(1500000,6,3300),(2400000,6,2200)],
 [(2800000,11,1000),(3000000,11,410),(3090000,11,135),(3115000,10,110),(3160000,10,300),(3300000,7,1000),(3500000,7,2200)],
 [(3800000,8,3700),(5000000,8,10000),(10000000,9,18000)],
 [(100000000,None,None)]
]

def run(i,j,k,w):
    x=evaluate(i,j,k)
    c=f"{math.ceil(float(x.upper())*10**10+1)/10**10:.10f}"
    if all(y<t for y,t in zip(values(i,R(c)),limits)) and x<R(c):
        w.writerow([i,j,k,c])
    else:
        assert j>i,(i,j,k,values(i,x))
        m=(i+j)//2
        run(i,m,k,w)
        run(m+1,j,k,w)


def generate(f,p):
    w=csv.writer(f,lineterminator="\n")
    starts=plans[p]+plans[p+1][:1]
    for (n,k,ppm),(end,*_) in zip(starts,starts[1:]):
        print(n,end,k,flush=True)
        while n<end:
            j=min(end-1,n+n*ppm//10**6)
            run(n,j,k,w)
            n=j+1
        f.flush()

if __name__=="__main__":
    with open(sys.argv[2],"w") as f:generate(f,int(sys.argv[1]))
