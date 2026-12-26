from scan import *
from propose_radial import propose
from radial import *
from decimal import Decimal
def generate(args,a,batch=11,degree=1,debug=False):
    args=[float(z) if isinstance(z,(np.floating,float)) else int(z) for z in args]
    st=clock()
    n,k,m=args[:3]
    p,v,w,b=propose(args,a,batch,degree,debug)
    base,s,L=angular(n,k,m,p,v,w,b,a)
    out=None
    for T in (8,9,10,11,12,13,14,15,16):
        lo,hi=1,40000
        while hi-lo>1:
            t=(lo+hi)//2
            sign,_=pair(n,s,L,A(t)/10000,T)
            if sign<0:lo=t
            else:hi=t
        D=f"{lo/10000:.4f}"
        sign,ratio=pair(n,s,L,A(D),T)
        if sign<0 and (out is None or ratio<out[0]):out=ratio,D,T
    ratio,D,T=out
    bd=base*ratio
    val=Decimal(bd.str(16,radius=False))
    upper=str((val*Decimal('1.0000005')).quantize(Decimal(1).scaleb(val.adjusted()-9)))
    print(*args[:3],len(v),len(w),p,a,D,T,[round(float(u),6) for u in L],round(float(ratio),7),base.str(12),bd.str(12),round(clock()-st,2),upper,flush=True)
    return dict(args=args,a=a,batch=batch,degree=degree,D=D,T=T,upper=upper)

if __name__=="__main__":
    for n,m in [(4096,0),(16384,2),(32768,16)]:
        args=arglist(n,.18 if not m else (.205 if n<30000 else .25),m,mode=0)
        args[-1]=.9 if n<30000 else .955
        args[9]=500
        generate(args,round(.36*n**(1/3)),12,1,True)
