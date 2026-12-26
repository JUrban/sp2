"""A third constraint from the partitions of a zero sum. See quad.md."""
from star_check import Q,check,X,profile,require,comb
import json,sys
from pathlib import Path

class Relation:
    def __init__(self,obj):
        self.T=Q(obj['T'])
        self.t=Q(obj['tau'])
        self.lo,self.hi,self.e=map(Q,obj['zone'])
        self.lam,*self.p=obj['rel']
        require(len(self.p)>0 and all(type(v)==int for v in obj['rel']) and self.lam>=0)
        require(0<self.e<=Q(1,200) and 2*self.e<self.T and Q(3,2)+2*self.e<self.lo<self.hi<=Q(39,25))
        require(1+self.T<self.lo and self.hi<2-self.t)
        self.bands=[(Q(z,100),m) for z,m in [(122,150),(140,90),(145,55),(147,48),(148,45)]]
        self.neg=3-self.lo+2*self.e
        require(self.neg>self.bands[-1][0])
        for a,m in self.bands+[(self.lo,40)]:
            # Degree 2 or degree 4 bound on the lines projected orthogonally to the output.
            s=4+4*self.e-a
            l=4*self.e**2/a
            q=((s-2+l)/(s-l))**2
            require(0<=q<Q(3,19))
            r=max(Q(1,15)-q,Q(1,85)-q/15)
            require(r>0 and (m+1)*r>1-q,'multiplicity',a,m)
        print("Projected multiplicities pass")
    def charge(self,a):
        return profile((a-self.lo)/(self.hi-self.lo),self.p)
    def radial(self,test,B):
        for j in range(1,41):
            test(B-j*self.charge(X)+self.lam*comb(j,2),self.lo,self.hi)
    def regions(self):
        # Slice the polygons in (U,L) by U.  A=2+2L-U, b=2+U.
        T,t,eps=self.T,self.t,self.e
        def pieces(low,high,amin,amax,adjust=None):
            # For a<=2 there is no need to impose L<=U separately.
            a,b=2-amax,2-amin
            pts=sorted({a+2*low,a+2*high,b+2*low,b+2*high,t})
            for l,r in zip(pts,pts[1:]):
                def bounds(u):
                    return max(low,(u-b)/2),min(high,(u-a)/2)
                m,n=bounds((l+r)/2)
                if m<n:
                    yield l,r,*bounds(l),*bounds(r),True,int(low>=T),adjust
        # A>=2 includes equality.
        pts=sorted({Q(0),T,2*T,4*T,t})
        for l,r in zip(pts,pts[1:]):
            for side in (0,1):
                def lim(u):
                    return max(side*T,u/2),min((1+side)*T,u)
                a,b=lim((l+r)/2)
                if a<b:yield l,r,*lim(l),*lim(r),False,side,None
        # Positive region and complement.
        yield from pieces(Q(0),eps,Q(1),self.lo)
        yield from pieces(Q(0),eps,self.lo,self.hi,lambda a:-self.charge(a))
        yield from pieces(Q(0),eps,self.hi,Q(2))
        yield from pieces(eps,T,Q(1),Q(2))
        yield from pieces(T,2*T,Q(1),Q(2))
        # Additional, stronger constraints on the negative bands.
        for j,(a,m) in enumerate(self.bands):
            b=self.bands[j+1][0] if j+1<len(self.bands) else self.neg
            yield from pieces(Q(0),2*eps,a,b,lambda y,m=m:Q(self.lam*(m-1),2))

if __name__=="__main__":
    path=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name("quad.json")
    obj=json.loads(path.read_text())
    check(obj,Relation(obj))
