"""Write proposed witnesses, calling the directed checker for their endpoints."""
from scan import *
from check import certify,propose
from decimal import Decimal
import json

def record(args):
    args=[float(z) if isinstance(z,(np.floating,float)) else int(z) for z in args]
    st=clock()
    v=propose(args)
    bd,s=certify(*args[:3],v)
    val=Decimal(bd.str(16,radius=False))
    upper=str((val*Decimal('1.00000002')).quantize(Decimal(1).scaleb(val.adjusted()-9)))
    print(*args[:3],len(v),bd.str(16),s.str(11),round(clock()-st,2),upper,flush=True)
    return dict(args=args,upper=upper)

def write(records):
    with open(here/'witnesses.json','w') as f:
        f.write('[\n'+',\n'.join('  '+json.dumps(x) for x in records)+'\n]\n')
if __name__=="__main__":
    data=[]
    for n,a,m,dk in [(16384,.18,0,2),(16384,.204,2,2),(65536,.186,0,5),(65536,.27,52,7)]:
        args=arglist(n,a,m,dk=dk,mode=1)
        if n>30000:args[-1]=.951
        data.append(record(args))
    write(data)
