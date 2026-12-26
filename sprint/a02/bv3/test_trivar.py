"""Check the cleared trivariate polynomial against rational triangle evaluations."""
from variance import *
from trivar import poly,diagonal

def assert_identity(w,coeff):
    p,_=polynomial(w)
    d=diagonal(w)
    h=max(p.degree(),d.degree())
    f=poly(w,coeff)
    R=lambda a: 1+sum(c*(a-1)**(j+1) for j,c in enumerate(coeff))
    for s,x,y in [(1,1,1),(1,1,3),(1,2,3),(3,2,4),(2,3,1)]:
        a,b,c=s,s*x*x,s*y*y
        val=0
        for l,u,v,t in [(a,b,c,x*y),(b,a,c,y),(c,a,b,x)]:
            z=Q(u+v-l,2*s*t)
            val+=R(l)*(p(z)-(1-Q(1,2*R(u))-Q(1,2*R(v)))*d(z))
        check=2*R(a)*R(b)*R(c)*(2*x*y)**h*(p-d).denom()*d.denom()*val
        assert f(s,x,y)==check

if __name__=='__main__':
    for n in (10,11,12):
        data=json.loads((HERE/f'variance/d{n}.json').read_text())
        for w,coeff in zip(data['caps'],data['coeffs']):
            assert_identity(w,coeff)
        print(n,'cleared polynomial PASS')
