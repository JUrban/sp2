from find import *

K = np.array([1, 3, 5, 7])
q, c, A, M = make(K)
q = np.array(q)
R = A / M
P = (q > K) @ np.array([1, 2, 4, 8])
B = (q % 2) @ np.array([1, 2, 4, 8])
