"""Coercivity of star constraints with rotation gauge. Run with assertions."""
import numpy as np
import sympy as s
from geometry.check_cells import orbit


def check(n, edges, N, d):
    H = 2*s.eye(n)
    for i,j in edges:
        H[i-1,j-1] = H[j-1,i-1] = -1
    roots = sorted(orbit(H, H.col(0)))
    A = H.inv()
    coeff = [tuple(A*s.Matrix(x)) for x in roots]
    assert len(roots) == N
    assert all(t.is_Integer and abs(t) <= 6 for x in roots+coeff for t in x)
    C = np.asarray(coeff, dtype=np.int64)
    R = np.asarray(roots, dtype=np.int64)
    adj = C @ R.T == 1
    assert (adj.sum(axis=1) == d).all()
    assert (2*(adj @ R) == d*R).all()
    # Sum of outer products for a root and its graph neighbors.
    sub = [i for i in range(N) if i == 0 or adj[0,i]]
    moments = s.Matrix(C[sub].tolist()).T * s.Matrix(R[sub].tolist())
    assert min(moments.eigenvals())*5 >= d+1
    touch = np.argwhere(np.triu(adj, 1))
    assert len(touch)*2 == N*d

    # Velocities have coordinates in the simple-root basis.
    M = np.zeros((N+len(touch)+n*(n-1)//2, N, n), dtype=np.int64)
    M[range(N),range(N)] = R
    for row,(i,j) in enumerate(touch, N):
        M[row,i] = R[i]-R[j]
        M[row,j] = R[j]-R[i]
    for row,(a,b) in enumerate(np.argwhere(np.triu(np.ones((n,n)),1)), N+len(touch)):
        M[row,:,a] = C[:,b]
        M[row,:,b] = -C[:,a]
    M = M.reshape((-1,n*N))
    G = M.T @ M
    K = np.kron(np.eye(N, dtype=np.int64), np.asarray(H, dtype=np.int64))

    # Floating point only proposes a certificate. Acceptance is integer arithmetic.
    L = np.rint(10**7*np.linalg.cholesky(G-0.05*K-0.001*np.eye(n*N)))
    assert np.abs(L).max() <= 60_000_000 and np.abs(G).max() <= 64
    L = L.astype(np.int64)
    assert 882*60_000_000**2 + 65*10**14 < 2**63
    D = 10**14*G - 5*10**12*K - L @ L.T
    assert np.abs(D).max() < 10**13
    margin = (2*D.diagonal()-np.abs(D).sum(axis=1)).min()
    assert margin > 0
    print(n, 'rows', len(M), 'columns', n*N, 'positive margin x10^14', margin, flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    e6 = [(1,3),(3,4),(2,4),(4,5),(5,6)]
    check(5, [(1,2),(2,3),(3,4),(3,5)], 40, 12)
    check(6, e6, 72, 20)
    check(7, e6+[(6,7)], 126, 32)
