"""Search and certify three-row blocks."""
from scan import *
from blocks import *
from pathlib import Path
import json

def design(n,mode=0):
    scales=[(14000,.194,1,-1),(15500,.199,1.8,0),(16384,.204,2.4,0),
            (18000,.214,4,0),(20000,.221,5,0),(24576,.230,9,0),
            (32768,.244,16,2),(40000,.250,23,3),(49152,.257,33,5),
            (57344,.262,42,6),(65536,.266,51,7)]
    a,m,dk=[np.interp(n,*[np.array(t) for t in zip(*[(r[0],r[i]) for r in scales])])
            for i in range(1,4)]
    args=arglist(n,a,round(m),dk=round(dk),mode=mode)
    args[9]=round(155+(n-14000)/500)
    args[-1]=.90 if n<25000 else .935 if n<49000 else .95
    return [float(x) if isinstance(x,(float,np.floating)) else int(x) for x in args]

def blocks(lo,hi):
    while lo<=hi:
        length=round(lo*np.interp(lo,[14000,16384,24576,32768,49152,65536],
                                  [.005,.006,.009,.011,.013,.014]))
        right=min(hi,lo+length)
        if right>=hi-1:right=hi
        yield lo,right
        lo=right+1

def generate(lo,hi,path):
    with open(path,'w') as f:
        for l,h in blocks(lo,hi):
            st=clock()
            n=(l+h)//2
            r=witness(l,h,design(n))
            table=dict(bounds(r,False))
            print(l,h,r['args'][1:3],output(table[n]),round(float(table[n].log())+.6041957587*n*log(2),4),
                  round(float(A(r['proof'][-1])*n*n),5),round(clock()-st,3),flush=True)
            print(json.dumps(r),file=f,flush=True)

if __name__=="__main__":
    generate(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3])
