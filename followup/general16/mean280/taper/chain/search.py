"""Optional numerical reconstruction of the degree-13 input from the tight LP conditions."""

from mpmath import mp

mp.dps = 55
I = list(range(1, 10)) + [12, 13]


def z(t):
    d = [t * 0 + 1, t]
    for i in range(1, 13):
        d.append(((2 * i + 14) * t * d[-1] - i * d[-2]) / (14 + i))
    return [d[i] for i in I]


def eq(*x):
    a = [z(t) for t in [*x[:5], mp.mpf(".5")]]
    return [1 + sum(v[i] * w for v, w in zip(a, x[5:])) for i in range(11)]


p = mp.findroot(
    eq, [-0.9742, -0.55957, -0.43612, -0.14942, 0.17639, 1.17, 170.08, 661.20, 3491.2, 3365, 623.24]
)
print([mp.nstr(x, 22) for x in p[:5]])
Z = [z(t) for t in [*p[:5], mp.mpf(".5")]] + [
    [mp.diff(lambda x: z(x)[i], t) for i in range(11)] for t in p[:5]
]
x = mp.lu_solve(Z, [-1] * 6 + [0] * 5)
print(mp.nstr(1 + sum(x), 35))
print([mp.nstr(t, 23) for t in x])
for digits in [14]:
    Q = 10**digits
    y = [int(mp.nint(t * Q)) for t in x]
    # use f0=Q-100 instead of Q
    print(digits, y[:9] + [0, 0] + y[9:], mp.nstr(1 + mp.mpf(sum(y)) / (Q - 100), 24))

from polynomials import ROOT

assert tuple([Q - 100] + y[:9] + [0, 0] + y[9:]) == ROOT
print("Rational coefficients reproduced.")
