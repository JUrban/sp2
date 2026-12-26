"""Sharpness for arbitrary color subsets in geometry/incomplete.md."""
from collections import Counter
import sympy as s
from geometry.check_cells import orbit


def check(n, edges, h, k):
    H = 2*s.eye(n)
    for i, j in edges:
        H[i-1, j-1] = H[j-1, i-1] = -1
    R = {tuple(map(int, H.inv()*s.Matrix(x))) for x in orbit(H, H.col(0))}
    assert len(R) == {5:40, 6:72, 7:126}[n]
    v = H.inv()*s.Matrix(h)
    assert v.dot(H*v) == 4 and all(t.is_Integer for t in v)
    v = tuple(map(int, v))
    zero = (0,)*n
    deleted = {zero, v} | {r for r in R if sum(a*b for a,b in zip(r,h)) == 2}
    lost = Counter(tuple(a+b for a,b in zip(p,r)) for p in deleted for r in R)
    histogram = Counter(count for x, count in lost.items() if x not in deleted)
    print(n, 'lambda', v, 'deleted', len(deleted), 'lost histogram', sorted(histogram.items()))
    assert max(histogram) == k


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    e6 = [(1,3),(3,4),(2,4),(4,5),(5,6)]
    check(5, [(1,2),(2,3),(3,4),(3,5)], (2,0,0,0,0), 3)
    check(6, e6, (1,0,0,0,0,1), 5)
    check(7, e6+[(6,7)], (0,0,0,0,0,1,0), 6)
