"""Minimum of the old signed test on the frequencies outside 2G."""

import numpy as np
from space import B, bits, check, dual, grid, index, integral, label


def lift():
    # The odd term vanishes here. The other coefficients are scaled by 256.
    reps = grid.orbits(dual)
    keys = [k for k in reps if label[k] != 0]
    for k, (q, _) in reps.items():
        check(np.all((label[q] != 0) == (label[k] != 0)))
    Y = bits[keys]
    r = np.zeros((len(keys), 65536), dtype=np.int64)
    t = np.zeros_like(r)
    r[:, 0] = 256
    D = integral(2 * B.inv())
    for sq, v in grid.shells():
        if sq == 5:
            continue
        x = v @ D
        check(not (x % 4).any())
        x = x // 4 % 4
        low = index(x)
        for j, k in enumerate(Y @ x.T % 4):
            a = 8 if sq == 2 else 1
            np.add.at(r[j], low, a * grid.real[k])
            np.add.at(t[j], low, a * grid.imag[k])
    check(not t.any())
    f = grid.walsh(r)
    for k, row in zip(keys, f):
        print(
            "Representative", k, "low orbit size", len(reps[k][0]), "scaled minimum", int(row.min())
        )
    check(f.min() == -448)
    print("PASS lower bound -7/4 on the additional frequencies")


if __name__ == "__main__":
    lift()
