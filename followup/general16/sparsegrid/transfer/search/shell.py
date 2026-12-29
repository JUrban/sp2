import os
from itertools import product
import numpy as np


def make():
    a = []
    for f in range(1, 16):
        for b in range(2):
            S = [i for i in range(16) if (i & f).bit_count() % 2 == b]
            T = [i for i in range(16) if i not in S]
            signs = np.array(list(product([-1, 1], repeat=8)), np.int8)
            signs = signs[(signs < 0).sum(axis=1) % 2 == 1]
            for j in T:
                for s in [-2, 2]:
                    x = np.zeros((len(signs), 16), np.int8)
                    x[:, S] = signs
                    x[:, j] = s
                    a.append(x)
    v = np.concatenate(a)
    assert ((v.sum(axis=1) % 4) == 0).all()
    np.save("shell.npy", v)
    return v
