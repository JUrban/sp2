"""Independent boundary and signed comparison using degree eight expansions."""
from flint import acb as C, arb as R, ctx
from pathlib import Path
from math import factorial
from re import findall
ctx.prec=144
assert __debug__
pi=R.pi()
chi=pi**2/12
eps=R(1)/500
h=R(3).sqrt()/2
p=2/pi

def series():
    # csc factor pi*v/sin(pi*v) and tan factor tan(T*v)/(T*v).
    a=[R(1)]
    b=[R(1)]
    for j in range(1,5):
        a.append(-sum(a[j-i]*(-pi*pi)**i/factorial(2*i+1) for i in range(1,j+1)))
        b.append((-(pi/2)**2)**j/factorial(2*j+1)
                 -sum(b[j-i]*(-(pi/2)**2)**i/factorial(2*i) for i in range(1,j+1)))
    # D increment integrates [(1+v)pi*v/sin(pi*v)-1]/v.
    D=[R(0)]+[a[j//2]/j for j in range(1,9)]
    Z=[R(0)]+[b[j//2] for j in range(1,9)]
    E=[x-y for x,y in zip(D,Z)]
    assert E[1]==0 and 0 in E[2] and 0 in E[3]+chi/3
    return E,Z
E,Z=series()

def poly(z,coef):
    v=C(coef[-1])
    for c in reversed(coef[:-1]):
        v=v*z+c
    return v

def disk(d):
    u=R(0,d.upper())
    return C(u,u)

def geometry(y,c):
    return pi*R(c)*R("1.072076")/(1+(2*pi*R(y)).cosh())

b0=geometry("2.13855",".3124486")
b1=geometry("2.13758",".3124486")
b2=geometry("2.18727",".3130743")

def cells(a,b,n):
    step=(b-a)/n
    for i in range(n):
        yield (a+i*step).union(a+(i+1)*step)

class Row:
    def __init__(self,n,L,lam,gamma,b,gain,rays=False):
        self.m=n*50_000_000
        self.L=L=R(L)
        self.t=t=L*199/200
        self.k=k=chi*L**2/2
        self.gamma=gamma=R(gamma)
        self.lam=lam=R(lam)
        self.b=b
        self.rho=r=b.sqrt()
        self.M=M=r**3*self.m
        self.f=f=k/1000+r/ R("1.96")
        self.rays=rays
        self.scale=R("2.58" if rays else "2.8")
        assert R(".24")<L<R("1.54") and L*(self.m*b).sqrt()>125
        assert R("2.26742e-6")<b<R("3.2e-6") and lam>0 and lam<R(".0190001")
        assert 0<gamma<1-k-lam and f<R(".002")
        assert 2*L-r>t and t*r<R(".25") and (4*L*L+t*t).sqrt()<R("3.5")
        assert (1-gamma*b)*(1+b)>1
        g=gamma*b*10**6/(2*R(2).log())
        assert R(gain)<g<R(gain)+R(".000001")
        assert self.m>=2*10**9
        if b is b1: assert self.m>=5*10**10
        m=R(self.m)
        arc=m*b*(lam*R(".46")-f*r)
        right=m*b*(lam-(R("3.49")+f)*r)
        assert arc>3 and right>3
        cost=(8*(61 if rays else m*m)*(-arc).exp()+(m*m+3)*(-right).exp())/r
        assert cost<R("1e-6")
        self.other=R("1e-6")
        exponent=M*(k*L/3*(1-(1-(t/L)**2)**R("1.5"))-k/1000-f)
        assert exponent>R(".5")
        self.factor=R("2.25")/pi*(-exponent).exp()
        self.outer=self.factor*(4*(L-t)+L/h*h.atanh())

    def coefficients(self,w):
        L,k,r=self.L,self.k,self.rho
        z=w-eps
        s=(L*L+z*z).sqrt()
        u=L/(s+z)
        V=k*L/12*(u*(u*u+3)-4)
        weight=(self.b*w*w).exp()*((3*L)/(L+2*s))**2
        x=r*w
        d=abs(x).upper()
        assert d<R(".01")
        # Cauchy tails from |D'|<=11, |Z|<=12 on |x|=.8.
        q=R(".8")
        errZ=12*p*(d/q)**9/(1-d/q)
        errD=11*q*(d/q)**9/(9*(1-d/q))
        offset=(self.lam-1+k)*w-k*eps-chi*eps*(w*w-w*eps+eps**2/3)
        A=V+self.f+offset+poly(x,E[4:])*r*w**4
        A+=disk((errD+errZ+4*self.b*d**3)/r**3)
        B=poly(x,Z[1:])*w+disk(errZ/r)
        return A,B,weight

    def absolute(self,N,short=False):
        L,t,b,r=self.L,self.t,self.b,self.rho
        def term(w):
            A,B,W=self.coefficients(w)
            d=(self.gamma*b-(1-self.gamma*b)*r*B.real).upper()
            extra=d*d/(2*(1-d)*r**3) if d>0 else R(0)
            exponent=self.M*((A+self.gamma*B).real.upper()+extra)
            assert exponent<R("-.5"), (w,exponent)
            return abs(W).upper()*exponent.exp()
        def integrate(a,b,n,vertical=False):
            return sum(term(C(2*L,-v) if vertical else C(v,-t))
                    for v in cells(a,b,n))*(b-a)/(pi*n)
        left=integrate(R(0),t,N,True)
        top=integrate(R(0),2*L,N)
        total=self.other+self.outer+left+top
        pole=R("1.01")/L*total
        mass=self.scale*(self.m*b).sqrt()
        if not short: return pole+mass*total
        tiny=integrate(R(0),R(".01"),100)
        base=pole+mass*(self.other+tiny)
        if self.rays: return base+mass*self.outer,base+mass*(self.outer-self.credit())
        return base+mass*(left+self.outer),base+mass*(left+self.outer)

    def credit(self):
        # Direct lower rectangles, decreasing density and decreasing ell.
        L,t=self.L,self.t
        def ell(y):
            z=chi*self.b*y*y
            return (-self.m1*(z*z/(2*(1-z))+self.gamma*self.b*z)).exp()
        Y=R("2.5")
        assert chi*self.b*Y*Y<1
        step=(Y-L)/2048
        cost=4*(L-t)*ell(L)
        for i in range(1,2049):
            y=L+i*step
            cost+=step*ell(y)/((y/L)**2-h*h)
        return cost*self.factor

    def signed(self,m1,N=1536):
        self.m1=m1
        hi,lo=self.absolute(N,True)
        L,t,b,r=self.L,self.t,self.b,self.rho
        cap=R("1.5" if self.rays else ".2")
        M1=m1*r**3
        scale=self.scale*(m1*b).sqrt()/pi/N
        terms=[]
        ceiling=R(0)
        def add(w,dw,ray=False):
            nonlocal ceiling
            A,B,W=self.coefficients(w)
            weight=W*dw
            if not ray:
                assert B.real>0
                e=(A-cap*B).real.upper()
                assert e<0
                ceiling+=abs(weight).upper()*(e*self.M).exp()
            terms.append((A,B,weight))
        if self.rays:
            for v in cells(R(0),t,N): add(C(2*L,-v),t)
            for v in cells(t,R("2.5"),N): add(C(0,-v),R("2.5")-t,True)
        for j in cells(R(".01"),2*L,N): add(C(j,-t),C(0,R(".01")-2*L))
        high=hi+scale*ceiling
        print("High incl. fixed costs",high.str(9),"low fixed costs",lo.str(9),flush=True)
        assert high<R(".99")
        stack=[(self.M,M1,-self.gamma,cap,0)]
        count=0
        worst=R(0)
        while stack:
            a,b,c,d,depth=stack.pop()
            M=a.union(b)
            g=c.union(d)
            val=scale*sum((W*((A-B*g)*M).exp()).real.upper() for A,B,W in terms)
            if lo+val<R(".98"):
                count+=1
                worst=worst.union(val).upper()
            else:
                assert depth<22,(a,b,c,d,val)
                if (b-a)>18*(d-c):
                    div=(a+b)/2
                    stack.extend([(a,div,c,d,depth+1),(div,b,c,d,depth+1)])
                else:
                    div=(c+d)/2
                    stack.extend([(a,b,c,div,depth+1),(a,b,div,d,depth+1)])
        print("Signed rectangles",count,"low incl. fixed costs",(lo+worst).str(9),flush=True)
        assert lo+worst<R(".99")

if __name__=="__main__":
    Row(45,"1.537",".0159",".004",b0,".008867",True).signed(25*10**8)
    Row(50,"1.535",".019",".011",b0,".024386").signed(28*10**8)
    source=Path(__file__).resolve().parents[2]/"a55/wide/laplace/contour.md"
    rows=findall(r"\| (\d+) \| ([.\d]+) \| ([.\d]+) \| ([.\d]+) \| ([.\d]+) \|",source.read_text())
    assert len(rows)==29
    for i,(n,L,lam,gamma,gain) in enumerate(rows):
        b=b2 if i>=19 else b1 if int(n)>=1000 else b0
        row=Row(int(n),L,lam,gamma,b,gain)
        val=row.absolute(1536)
        print(n,gain,val.str(9),flush=True)
        assert val<R(".99")
