"""Directed bounds on the Hermite overlap multiplier. Run with python-flint."""
from flint import arb as A, ctx
ctx.prec=128
lam=A(5)
eps=A(".06")
rad=A(".33")

def certify(R,u,s,threshold,cyl):
    def evalbox(x,y,grad=False):
        th=y if cyl else 1
        a=x+th*u
        c=lam*x+th*s
        B=rad**2-x*x if cyl else y*y
        L=1-a
        d=L**2+B
        if not d>0: return None
        if grad:
            da=2*(L+R)/d-4*R*L**2/d**2-2*c
            db=-1/d+2*R*L/d**2-2*lam-3*eps*lam**2*c
            dc=-2*a+3*eps*(c**2-lam**2*B)
            return (da+lam*dc-2*x*db,u*da+s*dc) if cyl else (da+lam*dc,2*y*db)
        return -d.log()+2*R*(1-L/d)-2*(a*c+lam*B)+eps*c*(c*c-3*lam**2*B)
    def visit(x,h,y,k,n=0):
        X=A(x,h); Y=A(y,k)
        if not cyl and X*X+Y*Y>rad**2: return 0
        g=evalbox(X,Y,True)
        if g is not None:
            v=evalbox(x,y)
            if v+abs(g[0])*h+abs(g[1])*k<threshold: return 1
        assert n<32,(x,h,y,k,v,threshold,cyl,R,u,s)
        h/=2; k/=2
        return sum(visit(x+i*h,h,y+j*k,k,n+1) for i in [-1,1] for j in [-1,1])
    y0=A(".5") if cyl else rad/2
    return visit(A(0),rad,y0,y0)

rows=[
    ("1.4","1.5",".02","-.5"),
    ("1.5","1.64",".05","-.7"),
    ("1.64","1.73",".07","-.85"),
    ("1.73","2.5",".1","-1"),
    ("2.5","3.35",".1","-1"),
]
alpha=A(".2106")
tail1=A(".873")
tail2=A("1.545")
if __name__=="__main__":
    for i,(l,r,u,s) in enumerate(rows):
        for R in [A(l),A(r)]:
            if i<4:
                T=min(A(0),alpha-A(".14")*R)
            else:
                T=A(".3")*R-tail1
                if R>3: T=min(T,A(".5")*R-tail2)
            n1,n2=[certify(R,A(u),A(s),T,cyl) for cyl in (False,True)]
            print(l,r,u,s,R.str(6),T.str(6),n1,n2)
    assert 2*rad/(1+rad)<A(".5")
