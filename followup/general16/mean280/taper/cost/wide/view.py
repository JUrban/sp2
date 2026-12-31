from opt import *
from pathlib import Path
import sys


def probe(a):
    T, x, data = read(a)
    w = data["y"] * data["wt"]
    w = w / w.sum()
    z = x.ravel()
    vals = np.repeat(w / 3, 3)
    v = ddiag(T, np.linspace(-1, 0.5, 301), [])[0]
    q = ddiag(T, np.linspace(0.5, cap, 9), [])[0]
    print(
        a,
        T.size,
        "D %.5f median %.5f" % (v.min(), np.median(v)),
        "mean upper",
        np.round(q, 2),
        "y",
        round(data["y"].sum(), 4),
    )
    print(
        "distribution",
        np.round(
            (T.size - 1) * np.histogram(z, np.linspace(0.5, cap + 0.0000001, 9), weights=vals)[0], 2
        ),
        "deviation",
        (T.size - 1) * np.dot(deficit(z), vals),
    )
    Z = T.linear(x, full=True)[0]
    a1 = read(a, T.size + 110, True)
    yy = a1.linear(x, full=True)[0]
    lo = w @ Z
    print("gap", lo * 1.0e6, "net", T.size + 110 * lo / (lo - w @ yy))


for a in sys.argv[1:]:
    probe(a)
