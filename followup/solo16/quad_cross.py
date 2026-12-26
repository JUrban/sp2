"""A second proof check for quad.md using polygon clipping and exact integers."""
from partner_cross import Q,Fraction,need,P,x,A,B,C
from star_cross import check,blend
from pathlib import Path
import sys,json

def clip(poly,f):
    verts=[]
    for p,q in zip(poly,poly[1:]+poly[:1]):
        h,k=f(*p),f(*q)
        if h>=0:verts.append(p)
        if h*k<0:verts.append(tuple((k*a-h*b)/(k-h) for a,b in zip(p,q)))
    return verts

def cover(poly):
    bs=sorted({b for a,b in poly})
    for l,r in zip(bs,bs[1:]):
        segments=[]
        for (c,d),(f,g) in zip(poly,poly[1:]+poly[:1]):
            if min(d,g)<=l and max(d,g)>=r:
                vals=tuple(c+(f-c)*(v-d)/(g-d) for v in (l,r))
                segments.append(vals)
        need(len(segments)==2)
        (a,p),(b,q)=sorted(segments,key=sum)
        need(a<=b and p<=q)
        if (a,p)==(b,q):continue
        yield l,r,(a+(p-a)*A)*(1-B)+(b+(q-b)*A)*B

class Extra:
    def __init__(self,obj):
        t=Q(obj['tau'])
        self.t,self.T=t,Q(obj['T'])
        e1,e2,e=map(Q,obj['zone'])
        self.lo,self.hi,self.e=e1,e2,e
        self.lam,*self.p=obj['rel']
        need(0<e<=Q(1,200) and 2*e<self.T and 2*e+3-e1<e1 and 1+self.T<e1<e2<2-t)
        need(min(self.lam,1)>=0 and all(type(v)==int for v in obj['rel']) and self.p)
        self.bands=[(Q(u,100),v) for u,v in zip([122,140,145,147,148],[150,90,55,48,45])]
        need(2*self.bands[0][0]<=4-e2 and self.bands[-1][0]<3+2*e-e1)
        for a,m in self.bands+[(e1,40)]:
            # Separately bound the numerator from above and the denominator from below.
            y=(2-a+4*e+4*e**2/a)/(4-a-4*e**2/a)
            need(0<y<1)
            t2=y*y
            # m+1 lines would violate a degree-2 or degree-4 moment inequality.
            need((m+1)>15*(1+m*t2) or
                (t2<Q(6,19) and (m+1)*(Q(1,85)-t2/15)>1-t2))
        print("Moment inequalities pass")
    def positive(self,a):
        return blend(self.p,(a-self.lo)/(self.hi-self.lo))
    def intervals(self,test,D):
        for j in range(41):
            test(D-j*self.positive(x)+self.lam*(j*(j-1)//2),self.lo,self.hi)
    def polygons(self):
        T,t,u,v,e=self.T,self.t,self.lo,self.hi,self.e
        bs=sorted({Q(2),2+t,3+4*T}|{Q(j,2) for j in range(5,15) if j<2*(3+4*T)})
        limits=[Q(4),4+2*e,4+4*e,4+2*T,4+4*T]
        for i,(l,r) in enumerate(zip(limits,limits[1:])):
            groups=[Q(1),Q(2),r/2]
            if i<2:groups.extend([a for a,m in self.bands]+[3+2*e-u])
            if not i:groups.extend([u,v])
            groups.sort()
            for a0,a1 in zip(groups,groups[1:]):
                charge=None
                if i==0 and a0==u:charge=self.positive
                if i<2 and self.bands[0][0]<=a0<3+2*e-u:
                    q=dict(self.bands)[a0]
                    charge=lambda y,q=q:Q(-self.lam*(q-1),2)
                for b0,b1 in zip(bs,bs[1:]):
                    poly=[(a0,b0),(a1,b0),(a1,b1),(a0,b1)]
                    poly=clip(poly,lambda a,b:b-a)
                    poly=clip(poly,lambda a,b:a+b-l)
                    poly=clip(poly,lambda a,b:r-a-b)
                    for left,right,a in cover(poly):
                        b=left+(right-left)*A
                        both=(a+b)/2
                        lo=1 if r<=4+2*T else both-1-T
                        low=lo+(both/2-lo)*C
                        yield low,both-low,b,left,right,a1<=2,charge

if __name__=="__main__":
    path=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name("quad.json")
    obj=json.loads(path.read_text())
    check(obj,Extra(obj))
