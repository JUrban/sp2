"""Radial LP with distance discontinuities from long-edge charges."""
from pricing import HERE,Column,dyad,Q,load,solve
from check_mid import source,cap_data,vector_data,size,approx,endpoint,reach
import json
import numpy as np
from pathlib import Path
import argparse

class LongPrices:
    def __init__(self,table):
        self.edges=e=list(map(Q,table['edges']))
        self.h=h=Q(table['h'])
        self.fees=f=list(map(Q,table['fees']))
        L=np.array(list(map(float,e[:-1])))
        proj=table.get('projected',False)
        U=np.array([float(reach(x,h) if proj else x+2*h) for x in e[1:]])
        w=np.array([float(size(x,h,proj)*b) for x,b in zip(e,f)])
        self.knots=np.unique(np.r_[L,U])
        mid=(self.knots[1:]+self.knots[:-1])*.5
        self.segment=np.zeros(len(mid)+2)
        for l,u,cost in zip(L,U,w):
            i,j=np.searchsorted(mid,[l,u])
            self.segment[i+1:j+1]=np.maximum(self.segment[i+1:j+1],cost)
        self.maxv=U[-1]+1.e-5
        self.meta={key:table[key] for key in ['edges','h','fees']}
    def __call__(self,v):
        # Apply the larger cost within 1e-10 of a jump.
        return np.maximum(self.segment[np.searchsorted(self.knots,v+1e-10)],
                          self.segment[np.searchsorted(self.knots,v-1e-10)])

class PriceColumn(Column):
    def __init__(self,row,base,prices):
        self.row=row
        ref=row if 'cap' in row else base['weighted'][row['source']]
        a=list(map(Q,row['a']))
        k=ref['power']
        p,f,c,T,N,A=cap_data(ref['cap'],k,Q(ref['self_shift']),Q(row['scale']),a)
        p,f,c,T,N,A,J=vector_data(row,ref['cap'],Q(row['scale']),a,p,f,c,T,N,A)
        if 'M' in row: M=Q(row['M'])
        else: M=N*Q(row.get('tangent','1'))
        self.Mexact=M
        self.N=N
        self.prices=prices
        super().__init__(approx(T),approx(N),k,approx(A/N),approx(M/N),approx(J/N))
        self.B,self.eta,self.norm=self.T,0.,0.
        if 'layer' in row:
            q=row['layer']
            self.B=approx(Q(q['B']))
            self.eta=approx(Q(q['mixed'][0]))
            self.norm=approx(sum(map(Q,q['outer'])))
    def mask(self,v):
        return (v>=self.T-1e-10)&(v<self.B-1e-10)
    def eval(self,v):
        extra=(2*float(self.Mexact)*self.eta-self.norm)*self.mask(v)
        return super().eval(v)+(extra-self.prices(v))/float(self.Mexact)**2
    def save(self,cost):
        return dict(self.row,M=str(self.Mexact),alpha=str(cost/self.Mexact**2))

def reprice(rows,prices,margin=2e-8,d=121,s=18.8,show=False,adjust=2):
    base=source()
    cols=[PriceColumn(row,base,prices) for row in rows]
    for cut in range(1+adjust):
        val,z,dual=solve(cols,d=d,s=s,maxv=prices.maxv,extra=np.r_[prices.knots,[col.B for col in cols]],
                    points=6601,margin=margin,show=show)
        print('LP',val,'costs',z[d+1:],flush=True)
        if show:print(dual,flush=True)
        if cut==adjust:break
        # The best tangent for a given dual distribution is explicit.
        for col in cols:
            v=dual.x
            q=(v<col.T-1e-10)*v**(-col.k)
            step=dual.weights@q
            if step>1e-6:
                L=dual.weights@col.mask(v)
                new=(step-dual.weights@(q*(1-q)*(col.gamma+col.surplus*q))+(dual.weights@prices(v)+col.norm*L)/col.M)/(step+L*col.eta)
                col.r=round(max(.9,min(new,1.1)),8)
                col.Mexact=col.N*Q(round(1e8*col.r),10**8)
    lag=list(map(dyad,z[:d+1]))
    costs=[dyad(max(c,0)) for c in z[d+1:]]
    caps=[col.save(c) for col,c in zip(cols,costs) if c>Q(1,10**10)]
    total=sum(Q(row['alpha'])*Q(row['M'])**2 for row in caps)
    den=endpoint(dyad(s),lag,total)
    upper=Q((den*10**15).floor()+1,10**15)
    for col,cost in zip(cols,costs):
        print('cut',round(col.T,7),'B',round(col.B,6),'k',col.k,'N',round(col.M,5),'g',round(col.gamma,4),
              'r',round(col.r,7),'D',round(approx(cost),8),'value',round(dual.score(col),9))
    print('Proposed',format(approx(upper),'.15f'),flush=True)
    return dict(prices.meta,s0=str(dyad(s)),laguerre=list(map(str,lag)),caps=caps,upper=str(upper))

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    p.add_argument('inputs',type=Path,nargs='*')
    p.add_argument('--prices',type=Path,default=HERE/'mid-fine.json')
    p.add_argument('--fresh',action='store_true')
    p.add_argument('--margin',type=float,default=2e-8)
    p.add_argument('--degree',type=int,default=121)
    p.add_argument('--s',type=float,default=18.8)
    p.add_argument('--verbose',action='store_true')
    p.add_argument('--adjust',type=int,default=2)
    a=p.parse_args()
    base=load(a.prices)
    rows=[] if a.fresh else base['caps']
    for src in a.inputs:rows.extend(load(src)['caps'])
    w=reprice(rows,LongPrices(base),margin=a.margin,d=a.degree,s=a.s,show=a.verbose,adjust=a.adjust)
    a.out.write_text(json.dumps(w,sort_keys=True,indent=2)+'\n')
