"""Exact checks for later refinements. Run from repository root."""
from runpy import run_path
from fractions import Fraction as Q

base = run_path("sprint/a21/check.py")
check, exp_bounds = base["check"], base["exp_bounds"]
pi0, pi1, p0, p1, T0 = (base[key] for key in ("pi0", "pi1", "p0", "p1", "T0"))
log2 = Q(".6931472")
check(exp_bounds(log2)[0] > 2, "log(2)")

# A12 endpoint Poisson variant.
b = Q("1e-8")
c1 = Q(1,1000)
check(1+Q(".1")+10000*Q("1e-4") < 3, "endpoint h'")
check(exp_bounds(3*pi0/(1+2*b))[0] > 2000, "C")
check(pi1**2*(1+c1)/(1-c1)**2 < 11, "Poisson height derivative")
check((1-c1)/(2*(1+c1)**2) > Q(".4"), "right normal derivative")
check(Q(".002")-Q("11e-6")-2*228*b > Q(".0019"), "inner descent")
check(Q(".001")-Q("1e-6")-2*36*b > Q(".0009"), "outer descent")
check(Q(".0019")-Q(".001") > Q("1e-4")/20, "remaining curvature")
check(Q(".0009")-Q(".0005") > Q("1e-4")/40, "remaining tail")
check(Q(5,13)-300*Q("1e-4") > Q(".3") and Q(".4")*Q(".3")/2 > Q(".05"), "extra descent")
check(3/T0 < 2 and Q(".4")/(pi1/2) > Q(".2") and p0-2*b > Q(".5"), "X(1)")
check(Q(16,3)*8 < 7**2, "E near p")
rho = Q("1e-8")
check(1400*(1+2*rho) < 1500 and 1+12000*rho < Q("1.001"), "sharper geometry")
check(2+76*p1 < 60 and 19*p1 < 13 and 13*Q("1.001") < 14, "sharper Taylor")
check((Q(".5")+12000*rho)*Q("1.001") < 1 and 61*rho < 1, "sharper tangent")
check((Q(10009**2,2)+120)*rho < 1 and 200*rho < 1, "sharper minimum")
check(1+19*p1 < 14 and 14*rho < 12000, "sharper endpoint")
check((1-12000*Q("4e-14"))*Q("1.265e-27")/(2*log2)>Q("9.125e-28"), "sharper bits")
check(Q("4e-14")**2 > Q("1.265e-27"), "example rho")
print("PASS  endpoint Poisson refinement")

# A14 square-root slit tilt.
Y, c = Q("3.7"), Q(".318")
t = 1/exp_bounds(pi0*Y,64)[0]
b, root, A = Q("2e-10"), Q("1.415e-5"), 54000
d = 2*b
check(1/(2*t)>A and pi1*c/(2*A*A) < b and root**2>b, "slit parameter range")
check(c/A < Q("6e-6") and 2*Y*t<1, "slit denominator")
err = (2*Y+p1)*t*t + t/2 + 2*Y*Y*t/(1-2*Y*t)
check(p0-err > Q(".6361") > 2*c, "bank margin")
R = 1-Q(144,A*A)
dr = 144*pi1/(R*A*A)
factor = 2/(R*(1+R))
check(factor < Q("1.00001"), "real U'")
check(factor*12*(pi1+dr*(1/R+1/(1+R))) < 40, "low U''")
check(Q("1.2")*b*root*8<1, "right rational second derivative")
M1 = Q("1.01")
check(Q("1.00001")+Q(".002")+60*root < M1, "real h'")
check(1-40*d-Q(".002")-60*root > Q(".997"), "left h'")
print("PASS  slit bank, branch and tilt bounds")

a = Q(".48")
check(Q(519,521)/2-8*d>a, "bounded primal heights")
eta = 1/exp_bounds(pi0*Q("1.6"))[0]
check(2/(1-eta) < 3 and Q("1.25")+Q("1.625")*3*2*eta < 2, "Cauchy circle")
check(Q(519,521)-5*d > Q(".98"), "large primal heights")
for j, num, fact, lim in ((1,8,1,17), (2,38,2,80), (3,300,6,625)):
    check(max(num/a,2*fact/(Q(".4")**j*Q(".98"))) <= lim, "normalized derivative")
check(88+626+3*17*80+2*17**3<15000 and 2+20000*b < Q("2.00002"), "J bound")
check(2*(1-40*(d+Q(".3")*root)) > Q("1.999"), "small-height U")
check(Q("1.01")-(Q("1.98")+76*p1)*b > Q("1.009"), "slit gap")
check(Q("1.009")**2/(2*(1+Q("1.009")*b))>Q(".508"), "slit tangent")
check(Q("2.00002")-min(Q("5.4"),Q("1.999")+Q(".508")) < Q("-.506"), "left cost")
print("PASS  slit displaced boundary")

check((1-p1)**2/2 > Q(1,18) and Q(1,18)-9*Q(".05")**2 > Q(1,20000), "fixed tail")
check((1240+76*M1)*b < Q(".0005") and (41+76*M1)*root < Q(".003"), "inner M")
check(Q("12e-6")+12*M1*b < Q(1,40000), "outer M")
check(p0-38*d>Q(".5") and Q(".5")-164*d>(1+d)/500 and Q(".25")-26*d>(1+d)/1000, "negative s")
k = Q(".997")
check(-2+176*b+M1<0 and 2*k-k*k/2-2*Q("1.00001")-120*b>Q("-.504"), "slit minimum")
check(6*root<Q(".01") and T0-114*root>1 and p0-9*b > Q(".5"), "slit cutoff")
check(Q(".55")+M1/9<1 and Q(".5")>M1/9 and 108*root<Q(".0016"), "slit E")
check(Q(".002")-Q(".0016")==Q(".0004")>Q(".506")*b, "slit right cost")
H=Q("3.5")
E=exp_bounds(pi0*H,64)[0]
check(Q("3.65")**2>1+H**2 and (1+d)/H**2+2*pi1*Q("3.65")/(E-1/E)<Q(".084"), "horizontal D'")
check(exp_bounds(Q("1.15")+Q(".084")*(1+d))[1] < H, "horizontal D")
check(Q("1.15")-Q("6e-6")>Q("1.14")>Q("1.01")>1+Q(".504")*b*b, "join margin")
check(Q(".01")-(Q(".99")+19*p1)*b>Q(".009") and p0*(1-Q(".99")*b)>Q(".6366"), "closing gap")
print("PASS  slit saddle, join, cutoff and right tail")

def verify_example(y, target, pkt):
    check(y>=Y and y-Q(1,4)/y > pkt, "packet threshold")
    amax = (exp_bounds(pi1*y,64)[1]+1/exp_bounds(pi0*y,64)[0])/2
    bmin = pi0*c/(2*amax**2)
    check(Q(".99")*bmin/(2*log2)>target,"slit bit gain")
    print(f"PASS  Y0 = {y}, gain > {target} bits per dimension")

verify_example(Q("4.023"), Q("1.5e-11"), Q("3.96"))
check(Q("2.2361")**2>5, "sqrt(5)")
verify_example(Q("4.295"), Q("2.71e-12"), Q("4.2361"))
verify_example(Q("4.136"), Q("7.38e-12"), Q("4.075"))

# A12 endpoint adaptation to the slit.
check(exp_bounds(Q("1.1")*pi1)[1]+Q(1,23)<36, "cosh(1.1*pi)")
R = 1-Q(18**2,A*A)
check(36/(R*(1+R))<20 and 2*20*100==4000, "Cauchy U'''")
check(76*M1<77 and Q(".002")-4154*b>Q(".0019"), "endpoint descent")
check(Q(".0009")*Q("1e-4")>b/10 and 1-Q("1e-8")*pi1**2/2>Q(".9"), "tiny v")
check(Q(".9")*Q(".3")/2 > Q(".1"), "extra derivative")
check(Q("12e-6")+12*M1*b < Q("1.3e-5") and Q("1.3e-5")+b/20<Q(1,40000), "slit far drop")
check(exp_bounds(Q("1.30")+Q("6e-6"))[1] < Y, "slit exponential tail")
check(8*root<Q(".002") and 100*root<Q(".002"), "improved parameters")
check(80*(2*root+Q(".3")) < 25 and 20061*root < 1, "improved left cost")
check((Q(".5")+100*root)*Q("1.002")<1 and 13*Q("1.002")<14, "improved tangent")
check(Q(68**2,2)+200 == 2512 and 2512*root<1, "improved minimum")
check(14*root<100 and p0*(1-b)>Q(".6366"), "improved gap")
print("PASS  endpoint slit refinement")


def verify_endpoint_example(y, target, pkt, rho):
    check(y>=Y and y-Q(1,4)/y > pkt, "endpoint threshold")
    amax = (exp_bounds(pi1*y,64)[1]+1/exp_bounds(pi0*y,64)[0])/2
    amin = exp_bounds(pi0*y,64)[0]/2
    check(rho**2>pi1*c/(2*amin**2), "endpoint sqrt b")
    check((1-100*rho)*pi0*c/(4*amax**2*log2)>target,"endpoint bit gain")
    print(f"PASS  endpoint Y0 = {y}, gain > {target} bits per dimension")


verify_endpoint_example(Q("4.0222"),Q("1.5239e-11"),Q("3.96"),Q("4.60e-6"))
check(Q("2.236069")**2>5, "sqrt(5)")
verify_endpoint_example(Q("4.2943"),Q("2.7579e-12"),Q("4.236069"),Q("1.96e-6"))
