"""Optional numerical construction of the three corrections, kept separate from verification."""

from mixfit import *
from fractions import Fraction as Q


def moments(v):
    # Given the 37 Chebyshev moments return the first 37 ordinary moments.
    h = [int(round(x * 2**42)) for x in v]
    row = [1]
    result = []
    for k in range(37):
        result.append((1 << (108 - 3 * k)) * sum(i * j for i, j in zip(row, h)))
        z = [0] * (len(row) + 1)
        for i, j in enumerate(row):
            z[i] -= 2 * j
            z[abs(i - 1)] += 3 * j
            z[i + 1] += 3 * j
        row = z
    return result + [x << 108 for x in h[37:]]


def run(name, r):
    a = setup(name, 4700)
    rank = 23
    c, v, C, z, p = price(a, rank=rank, r=r)
    A, s = a["A"][:, :rank], a["s"][:rank]
    t = lambda v: moments(A @ (v / s))
    res = dict(
        c=int(np.floor((c - 0.00020) * 1.0e5)),
        upper=int(np.ceil((C + 0.00020) * 1.0e5)),
        v=t(v),
        z=t(z),
        p=[round(float(q) * 2**40) for q in p],
    )
    print(name, res["c"], res["upper"], np.round([v @ v, v @ z, z @ z, p.sum()], 5))
    return res


names = ["eighth", "twentieths", "fifth"]
if __name__ == "__main__":
    d = {n: run(n, r) for n, r in zip(names, [0.033, 0.05, 0.06])}
    Path("correction.json").write_text(json.dumps(d, sort_keys=True, indent=2) + "\n")
