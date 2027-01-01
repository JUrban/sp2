"""Convert a trial to rational data, enforcing all the equality rows."""

import json, sys
from math import lcm, gcd
import numpy as np
from scipy.linalg import qr
from flint import fmpq_mat
from law import Q, equations, Formula


def round_trial(path, output):
    dat = np.load(path)
    B = tuple(map(int, dat["B"][:3]))
    assert dat["B"][3] == 0 and int(dat["D"]) == 5
    x = dat["x"][:-2]
    A = []
    for row in equations(B):
        D = lcm(*(q.denominator for q in row))
        A.append([int(q * D) for q in row])
    C = np.array(A, float)
    assert C.shape == (44, len(x) + 1)
    print("equalities before", abs(C @ np.r_[x, 1] / C.__abs__().max(axis=1)).max())
    D = 10**22
    a = [round(Q(float(b)) * D) for b in x]
    scale = np.maximum(1.0e-7, np.abs(x))
    F = C[:-1, :-1] * scale
    _, R, p = qr((F / np.linalg.norm(F, axis=1)[:, None]), pivoting=True, mode="economic")
    p = p[:43]
    L = fmpq_mat([[row[j] for j in p] for row in A[:-1]])
    y = fmpq_mat([[-sum(b * c for b, c in zip(row, a + [D]))] for row in A[:-1]])
    r = L.solve(y)
    m = lcm(*(int(v.denominator) for v in r.entries()))
    a = [b * m for b in a]
    for j, q in zip(p, r.entries()):
        a[j] += int(q * m)
    D *= m
    d = gcd(D, *a)
    D //= d
    a = [b // d for b in a]
    print(
        "bits",
        D.bit_length(),
        "max change",
        np.max(abs((np.array([b / D for b in a]) - x) / scale)),
    )
    Formula(B, D, a)
    with open(output, "w") as f:
        json.dump({"degrees": B, "scale": D, "numerators": a}, f, indent=1)
        f.write("\n")


if __name__ == "__main__":
    round_trial(*sys.argv[1:])
