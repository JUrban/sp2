"""Finite spectral obstruction by a slit Green potential, with Arb."""
from flint import arb as A, acb as C, ctx

if not __debug__:
    raise RuntimeError("Enable assertions.")
ctx.prec=128
coefficients="""
0.7613530729331 -1.005248231701 0.3325180950941 -0.1231486536159
0.0476670425552 -0.01865955760546 0.007320571229762 -0.002873277306533
0.001127874293655 -0.0004427504915566 0.0001738045437894 -6.822815771758e-05
2.67833038913e-05 -1.051353565357e-05 4.12588696662e-06 -1.615993463315e-06
6.2394941471e-07 -2.152534638174e-07
"""
f=list(map(A,coefficients.split()))
D=A("2.02728")
a=A(".636")
r=(1+(D*D+1).sqrt()-D)/4
c=(D-1)/2
x=A(".6207")
N=8192

def J(t):
    return a/(t+(t*t+a*a).sqrt())

def poly(z):
    result=C(0)
    for j in range(len(f)-1,0,-1):
        result=z*(result+f[j]/(2*j))
    return result.real

def main():
    bound=sum(2*j*abs(b) for j,b in enumerate(f))
    bound+=sum(map(abs,f))*(a/(2*r)+a**2/(4*r*r))
    bound+=a/r+a*a/(r*r)
    assert bound<20
    assert 20*(A.pi()/(2*N))**2/8<A("1e-7")
    for j in range(N+1):
        y,t=(A.pi()*j/(2*N)).sin_cos()
        z=C(t,y)
        mirror=C(0,1)*J(C(2*r,a*t))
        assert abs(mirror)<1
        g=-f[0]*abs(mirror).log()+poly(z*z)-poly(mirror*mirror)
        assert g+abs(C(r,a*t)).log()<A("1e-8"),(j,g)
    s,b=J(x-r),J(x+r)
    at_x=f[0]*(s/b).log()+poly(-s*s)-poly(-b*b)
    margin=at_x-2*(1+c/(2*x)).log()
    assert margin>A(".0000049")
    print("Line bound verified at",N+1,"nodes. Curvature bound",bound.str(8))
    print("Margin before interpolation cost",margin.str(12))

if __name__=="__main__":main()
