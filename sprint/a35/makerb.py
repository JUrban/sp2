from make_radial import recipe
from radial_blocks import *
from time import perf_counter as clock
def tryone(lo,hi,large=False,batch=11,debug=False):
    n=(lo+hi)//2
    args=recipe(n,large)
    args[9]=-350 if not large else -480
    args=[float(z) if isinstance(z,float) else int(z) for z in args]
    st=clock()
    row=witness(lo,hi,args,round(.36*n**(1/3)),batch,1,debug)
    data=dict(bounds(row,False))
    print(lo,hi,args[1:3],row['D'],data[n],round(clock()-st,3),flush=True)
    return row,data
def make(lo,hi,path,width=.004,large=False):
    from compare import prior
    baseline=prior()
    with open(path,'w') as f:
        while lo<=hi:
            h=min(hi,lo+round(width*lo))
            if h+1==hi:h+=1
            r,t=tryone(lo,h,large)
            worst=max(float(Decimal(d)/baseline[n]) for n,d in t.items())
            if worst>.68 and h-lo>=8:
                h=(lo+h)//2
                r,t=tryone(lo,h,large)
                worst=max(float(Decimal(d)/baseline[n]) for n,d in t.items())
            print("worst",round(worst,6),flush=True)
            print(json.dumps(r),file=f,flush=True)
            lo=h+1
