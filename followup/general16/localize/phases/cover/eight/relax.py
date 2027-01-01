from family import *
import networkx as nx
from scipy.optimize import linprog
import scipy.sparse as sp


def full(p):
    _, _, c, h, cells = p
    I = [i for L in cells.values() for i in L]
    X = np.vstack([R[i] for i in I] + [outer(c), outer(h)])
    u = np.array([16] * (len(I) * 32) + [1] * 1024)
    G = X @ X.T
    mask = G.diagonal()[:, None] + G.diagonal() - 2 * G < 32
    np.fill_diagonal(mask, 0)
    return I, u, mask


def test(i, p):
    I, u, mask = full(p)
    G = nx.from_numpy_array(mask)
    K = list(nx.find_cliques(G))
    print(i, len(K), Counter(map(len, K)), flush=True)
    a, b = zip(*((j, k) for j, c in enumerate(K) for k in c))
    D = sp.coo_matrix((np.ones(len(a)), (a, b)), shape=(len(K), len(mask)))
    s = linprog(-u, A_ub=D, b_ub=np.ones(len(K)))
    print("LP", -s.fun, Counter(round(float(x), 2) for x in s.x), flush=True)


if __name__ == "__main__":
    T8 = [list(map(int, l.split())) for l in open("reps")]
    for i in [0, 1, 6]:
        p = options(T8[i])[0]
        test(i, p)
