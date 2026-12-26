"""Exact scalar verification for the conversion proof. Python standard library only."""
from fractions import Fraction as Q


def check(statement, what):
    if not statement:
        raise ArithmeticError(what)


def atan_inv(n, terms):
    return sum(Q((-1)**k, (2*k+1)*n**(2*k+1)) for k in range(terms))


def exp_bounds(x, n=32):
    """For x>0, bracket exp(x) by a positive series and geometric remainder."""
    check(0 < x < n+2, "exp series ratio")
    term = total = Q(1)
    for k in range(1, n+1):
        term *= x/k
        total += term
    return total, total + term*x/(n+1)/(1-x/(n+2))


# Machin identity, alternating series. P and T suffixes 0,1 are lower,upper.
pi0, pi1 = Q("3.14159265"), Q("3.14159266")
check(pi0 < 16*atan_inv(5, 8)-4*atan_inv(239, 5), "lower pi")
check(pi1 > 16*atan_inv(5, 9)-4*atan_inv(239, 4), "upper pi")
T0, T1, p0, p1 = pi0/2, pi1/2, 2/pi1, 2/pi0
check(exp_bounds(pi0)[0] > 23 and exp_bounds(pi1)[1] < Q("23.2"), "exp(pi)")
B = Q("1e-16")  # maximal admissible b, unrelated to the Poisson integral
d, sqrtB = 2*B, Q("1e-8")
check(sqrtB**2 == B, "sqrt")
print("PASS  elementary constants")

check(2+3*T1 < 7 and pi1**2 < 10 and pi0**3 > 30, "strip majorants")
c = Q(5, 2)
check(3*c < 8 and 6*c**2 < 38 and 18*c**3 < 300, "Cauchy Z")
check(7*c < 18 and 14*c**2 < 88, "Cauchy D")
check(1 < pi0**2/6 and pi1**2/6 < 2 and pi1**2/20 < 1, "sinh comparisons")
check((Q("23.2")+Q(1,23))/2 < 12, "cosh(pi)")
check(p0/25 > Q(".01") and T0/144 > Q(".01"), "vertical sides for Z'")
check(1/(1-pi1**2/128) < Q("1.2") and Q(2,3)**2 < Q(1,2), "barrier data")
check(Q(2,3)/120 > Q(1,200), "barrier minimum")
check(2*pi0/3 > 2 and min(Q(5,11),Q(2,5))/200 >= Q(1,500), "short heights")
check(p0-38*d > Q(".5") and 164*d < Q("1e-12"), "negative s")
check(Q(".5")-164*d > (1+d)/500 and Q(".25")-26*d > (1+d)/1000, "negative drop")
print("PASS  unperturbed descent inputs")

eta = Q(1,520)
check(Q(1,23**2) < eta and (1-eta)/(1+eta)/2-8*d > Q(".48"), "bounded heights")
tanbound = Q("1.004")
check((1+eta)/(1-eta) < tanbound and 2*pi1/(1-eta)**2 < 7, "tan and derivative")
check(2*pi1**2*(1+eta)/(1-eta)**3 < 23, "second tan derivative")
check(tanbound+Q("1.5")*7*4*eta < 2, "large-height Z'")
check(2*tanbound+14*2*eta+Q("1.5")*23*8*eta < 4, "large-height Z''")
check((1-eta)/(1+eta)-d > Q(".98"), "large-height Re Z")
a = Q(".48")
check(18+38/a+(8/a)**2 < 400, "J'' short")
a = Q(".98")
check(18+4/(4*a)+(2/(2*a))**2 < 400, "J'' long")
check(400*2 == 800, "J")
check(T0-8*(d+sqrtB)>1 and T1+38*(d+sqrtB)<2, "local bounds")
check(88+300+3*38*2+2*2**3 < 700, "J'' derivatives")
check(2*(1+700*(d+sqrtB)) < Q("2.00003"), "local J")
print("PASS  enlarged strip and displaced primal geometry")

delta = Q(1,8000)
check(exp_bounds(3*pi0/(1+d))[0] > 1/delta, "Poisson height")
check((1+delta)/(1-delta) < Q("1.001") and Q("23.2")/(1-delta)**2 < 24, "cotangent")
check(pi1*Q("1.001")*24 < 100, "U''")
k = Q(".9987")
check(10**4*sqrtB <= Q(".0001") and 1+Q(".0011") < 2, "h' upper")
check(1-100*d-Q(".0011") > k and 100+2*10**4 == 20100, "h' lower and h''")
loss = Q(".99")
check(2-loss-(2*loss+76*p1)*B > Q("1.009") and 19*p1<13, "gap Taylor")
h = Q("1.009")
check(h*h/(2*(1+h*B)) > Q(".508") and 13*h < 14, "gap tangent")
C = Q("1.493")
check(Q("2.00003")-Q(".508") < C and 14 < 5000 and 800 < 5000, "left cost")
print("PASS  Poisson tilt and primal cost")

# All fractional powers are checked by raising positive expressions to power 100.
def power_below(n, target):
    return target>0 and B**n < target**100


check(power_below(57,Q(".0001")/(20100+400*38)), "short perturbation")
check(power_below(57,(Q(".0001")-Q("1e-6"))/(10**4*B+6*400)), "long perturbation")
check((Q(1,500)-Q(".0001"))/2 > Q(1,2000), "integrated decrease")
check(Q(1,1000)-Q(".0001") > Q(1,2000), "tail decrease")
check(-2+176*B+1 < 0 and Q(88,6)<15, "left saddle signs and Taylor")
check(2*k-k*k/2-120*B > Q("1.498") and Q("1.498")-C == Q(".005"), "linear gain")
check(1-(T1/100)**2/6 > loss and T0*loss/3 > Q(".5") and T1/(3*loss) < Q(".55"), "sine")
rmax=Q("1e-6")
check(power_below(43,rmax) and T0-38*rmax>1 and 2*rmax<Q(".01"), "right cutoff")
check(power_below(14,Q(".012")/2), "endpoint perturbation")
check(Q(".55") + Q(".012") < 1 and Q(".5") > Q(".012"), "x*")
check(p0-rmax**2 > Q(".5") and power_below(29,Q(".0001")/4), "E")
check(Q(".001")-Q(".0001") == Q(".0009"), "right cost")
check(1-loss-(loss+19*p1)*B > Q(".009"), "reconstruction endpoint")
check(p0*(1-loss*B)>Q(".636"), "packet gap threshold")
print("PASS  saddle, reconstruction and tail constants")

# Sole bridge from the stated example profile to the conversion theorem.
Y = Q("6.77")
b = Q("1.265e-27")
check(4 <= Y < Y+1 <= 20 and 0 < b <= B, "arc range")
check(Q("1.98")*(Y+1)**2/exp_bounds(2*pi0*Y,100)[0] < Q("1e-6"), "arc amplitude")


def moment(k, lower):
    def f(x):
        return x*x/k+2*x/k**2+2/k**3
    return f(Y)-f(Y+1)/exp_bounds(k,64)[0 if lower else 1]


I = moment(3*pi1,True)-2*moment(4*pi0,False)+moment(5*pi1,True)
poisson = Q("3.96")*pi0*I/exp_bounds(3*pi1*Y,160)[1]
check(poisson > Q("1.266e-27") > b, "profile moment")
check(exp_bounds(Q(".694"))[0] > 2 and loss*b/(2*Q(".694")) > Q("9e-28"), "bits")
print("PASS  example profile implies b = 1.265e-27, bit gain > 9e-28")
