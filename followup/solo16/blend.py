"""Pool angular charges before paying for common centers. Fixed relative prices."""
import argparse,json
from pathlib import Path
import numpy as np
from pricing import HERE,load,solve
from check_mid import Q,source,combined,cap_data,approx,dyad,endpoint
from envelope import upper
from assemble import LongPrices,PriceColumn

def collective(base,rows):
    data={}
    for row in rows:
        rec=row if 'cap' in row else base['weighted'][row['source']]
        key=rec['cap']['s0_hex'],row['scale'],tuple(row['a']),rec['power']
        if key not in data:
            p=cap_data(rec['cap'],rec['power'],Q(rec['self_shift']),Q(row['scale']),list(map(Q,row['a'])))[0]
            data[key]=[rec['power'],Q(0),p]
        data[key][1]+=Q(row['alpha'])
    return list(data.values())

def charges(w,base,rows,sub=1):
    h=Q(w['h'])
    H=combined(h,collective(base,rows))
    orig=list(map(Q,w['edges']))
    edges=[orig[0]]
    fees=[]
    for l,r in zip(orig,orig[1:]):
        for i in range(sub):
            x=l+(r-l)*(i+1)/sub
            val=max(upper(g,1-x/2,1-edges[-1]/2) for g in H)
            fees.append(max(Q(0),Q((val*10**10).floor()+1,10**10)))
            edges.append(x)
    print("Combined positive bins",sum(x>0 for x in fees),"of",len(fees),
          "sum",approx(sum(fees)/sub),"prior",approx(sum(map(Q,w['fees']))),flush=True)
    return dict(h=str(h),edges=list(map(str,edges)),fees=list(map(str,fees)),projected=True)

class Bundle:
    def __init__(self,cols,weights):
        self.T=max(c.B for c in cols)
        self.cols=cols
        self.ratio=np.array([approx(v/sum(weights)) for v in weights])
    def eval(self,v):
        return sum(a*c.eval(v) for a,c in zip(self.ratio,self.cols))

def blend(w,sub=1,d=121,s=18.8,margin=2e-8,show=False):
    base=source()
    rows=[dict(row,alpha=str(Q((Q(row['alpha'])*2**82).floor(),2**82))) for row in w['caps']]
    rows=[r for r in rows if Q(r['alpha'])>0]
    table=charges(w,base,rows,sub)
    prices=LongPrices(table)
    cols=[PriceColumn(row,base,prices) for row in rows]
    costs=[Q(row['alpha'])*Q(row['M'])**2 for row in rows]
    cuts=np.r_[prices.knots,[c.T for c in cols],[c.B for c in cols]]
    val,z,dual=solve([Bundle(cols,costs)],d=d,s=s,maxv=prices.maxv,extra=cuts,points=6401,margin=margin,show=show)
    if show:print(dual,flush=True)
    weight=dyad(z[-1])
    lag=list(map(dyad,z[:-1]))
    for row in rows:row['alpha']=str(Q(row['alpha'])*weight/sum(costs))
    density=endpoint(dyad(s),lag,weight)
    up=Q((density*10**15).floor()+1,10**15)
    print("Proposed",format(approx(up),'.15f'),flush=True)
    return dict(table,caps=rows,s0=str(dyad(s)),laguerre=list(map(str,lag)),upper=str(up))

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('input',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--sub',type=int,default=1)
    p.add_argument('--degree',type=int,default=121)
    p.add_argument('--margin',type=float,default=2e-8)
    p.add_argument('--verbose',action='store_true')
    a=p.parse_args()
    w=blend(load(a.input),a.sub,a.degree,margin=a.margin,show=a.verbose)
    a.output.write_text(json.dumps(w,separators=(',',':'),sort_keys=True)+'\n')
