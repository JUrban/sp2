from mult import *
from s4 import raw
from find import make, linprog


def symmetric(s):
    k = s.blocks
    n = len(k)
    q = s.q
    p = [i for i in permutations(range(n)) if list(k[list(i)]) == list(k)]
    _, c, A, M = make(k)
    J = np.ravel_multi_index(q.T, k + 2)
    X = sum(A[np.ix_(J, np.ravel_multi_index(q[:, i].T, k + 2))] for i in p)
    return X, M[J] * len(p)
