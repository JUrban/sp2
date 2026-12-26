"""Integer interval audit of the notch cost, a55/wide/notch.md at 3bb526f."""
import sys
from pathlib import Path
sys.path.append(str(Path(__file__).resolve().parents[2] / "a52"))
from enclose import I, Interval, pi
if not __debug__:
    raise RuntimeError("Enable assertions")

T, p = pi/2, 2/pi
chi = T*T/3
eps, lam, r = I(".002"), I(".017"), I(".5")
lo, hi = I("2.26742e-6"), I("2.46902e-6")
a, b = lo.sqrt(), hi.sqrt()
ln2 = I(2).log()


def log(x):
    k = 0
    while x > 2:
        x /= 2
        k += 1
    while x < 1:
        x *= 2
        k -= 1
    return x.log()+k*ln2


def upper_exp_neg(x):
    """Enclose a rational upper bound for exp(-x) by positive series."""
    assert x > 0
    out = I(1)
    u = x/16
    for j in range(14, 0, -1):
        out = 1+out*u/j
    for j in range(4):
        out = out*out
    return 1/out


def slope(y, c):
    return pi*I(c)*I("1.072076")/(2*(pi*I(y)).cosh()**2)


def cells(length, N):
    for i in range(N):
        yield length*Interval((I(i)/N).lo, (I(i+1)/N).hi)


def bounds():
    R, g = I("3.4"), I(".12")
    assert 9+I("1.54")**2 < R**2 and R*b < I(".01")
    q = I(".8")
    assert (11/(6*q**5)+12*p/q**6)/(1-I(".01")/q) < 36
    loss = g+p*I("2.85")*I("1.54")**2/2
    assert I(".005")*(1-g*hi) > b*loss
    tail = loss**2*b/(2*(1-loss*hi))
    rest = 36*b**3*R**6+4*hi*R**3+g*I("2.85")*p*b*R**2/2
    assert tail < I(".0045") and rest < I(".003")
    print("Gap and analytic errors", tail.display(), rest.display())


def verify(beta, m, length, gamma, threshold, upper, N=1536):
    L, gam = I(length), I(gamma)
    t0 = L-I(".01")
    k = chi*L*L/2
    C = k*L/3
    assert lo < beta < hi and I("1.42") < L < I("1.54")
    assert 0 < gam < I(".12") and k < 1-lam-gam
    assert (1-gam*beta)*(1+beta) > 1 and p*(1-gam*beta) > I(".6366")
    rho = beta.sqrt()
    power = m*beta*rho
    assert I(".198")*power > I(".5")
    r2 = (1+r)**2

    def segment(j, t):
        x = j-eps
        y2 = t*t
        A = L*L+(x*x-y2)
        assert A > 0
        norm = (A*A+4*x*x*y2).sqrt()
        s2 = (norm+A)/2
        s = s2.sqrt()
        # If S=s+ixt/s, then u=(S-x-it)/L = d(1-it/s).
        d = (s-x)/L
        V = C*((3*d+d**3*(1-3*y2/s2))/4-1)
        weight = r2/(r*r+2*r*s/L+norm/(L*L))
        j2 = j*j
        Q = V-eps*(k+chi*(j2-y2-eps*j+eps*eps/3))
        Q -= pi**4*rho*(j2*j2-6*j2*y2+y2*y2)/288
        Q -= pi**4*beta*j*(j2*j2-10*j2*y2+5*y2*y2)/225
        Q += I(".003")
        if not j > I(".005"):
            Q += I(".0045")
        assert Q < I("-.2")
        result = weight*upper_exp_neg(-power*(Q+I(".002")))
        return Interval(result.hi, result.hi)

    arc = sum(segment(I(3), t) for t in cells(t0, N))*t0/N
    bridge = sum(segment(j, t0) for j in cells(I(3), N))*3/N
    local = (9*beta).exp()*(arc+bridge)/pi
    h = (1-r*r).sqrt()
    gap = 1-(t0/L)**2
    D = C*(1-gap*gap.sqrt())-k*eps/2
    assert D > I(".2")
    ray = r2/pi*((L-t0)/(r*r)+L/(2*h)*log((1+h)/(1-h)))
    ray *= upper_exp_neg(power*(D-I(".002")))
    total = (ray+local+I("1e-6"))*(I(".72")+I("2.8")*(m*beta).sqrt())
    gain = gam*beta/(2*ln2)
    assert total < I(upper) < I(".99"), total.display()
    assert threshold < 10**12*gain < threshold+1
    print("n", 2*m, "ray and local upper bounds", ray.display(), local.display(),
          "total upper", total.display(), "gain", gain.display(16))


if __name__ == "__main__":
    bounds()
    B = slope("2.17363", ".3129091")
    H = slope("2.18727", ".3130743")
    for row in [(B, 39, "1.53", ".014", 24934, ".931"),
                (B, 40, "1.52", ".03", 53430, ".904"),
                (B, 50, "1.45", ".11", 195912, ".558"),
                (H, 45, "1.53", ".014", 22898, ".866"),
                (H, 50, "1.48", ".08", 130848, ".853")]:
        beta, m, *rest = row
        verify(beta, m*10**8, *rest)
