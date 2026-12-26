"""Generate representative Casimir radial witnesses."""
from generate import *
from make_blocks import design
def recipe(n,large):
    if large:
        args=design(n)
        args[9]=550 if n<30000 else 800
    else:
        a=float(np.interp(n,[3000,3500,4096,5000,6000,8192,12000,16384,32768,49152,65536],
                           [.16,.162,.166,.169,.171,.175,.179,.181,.184,.185,.186]))
        dk=round(n/12000)
        args=arglist(n,a,0,dk=dk,mode=1)
        args[9]=550
    args[-1]=.90 if n<25000 else .935 if n<49000 else .95
    return args

if __name__=="__main__":
    with open(sys.argv[1],"w") as f:
        for i in sys.argv[2:]:
            n=int(i)
            for large in ([False,True] if n>=14000 else [False]):
                args=recipe(n,large)
                r=generate(args,round(.36*n**(1/3)),14,1)
                print(json.dumps(r),file=f,flush=True)
