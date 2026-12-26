"""Exact LP bounds for packings with limited average close neighbor counts."""
from fractions import Fraction as F
from math import comb, factorial

# Basis L_k^(n/2-1)(u) in increasing order for P.
C = {
  5: [17956437677, 3094604545, -383340485, -229861351,
     66719626, 84118168, 21107521, -8379631, -7035203, 180336,
     2129844, 886774, -309268, -309765, -267, 105771],
  6: [22369730191, 5000847555, 132811138, -292334380, -34128482,
      68886987, 44765629, 7973839, -5439151, -3575659, 173107,
      1363835, 764412, 156205, -32543, 10468],
  7: [28341407654, 7559760271, 911334339, -242781755, -121284742,
      30028982, 52564390, 24796540, 2516766, -3758874, -2091370,
      304271, 1043399, 742938, 276356, 58124],
}


def laguerre(n, k, j):
    value = F((-1)**j, factorial(j))
    for i in range(k-j):
        value *= F(2*k+n-2-2*i, 2*i+2)
    return value


def poly(n, fourier):
    return [sum(c * laguerre(n, k, j) * (-1)**(fourier*k)
                for k, c in enumerate(C[n]) if k >= j)
            for j in range(len(C[n]))]


def shift(P, a):
    return [sum(P[k] * comb(k, i) * a**(k-i) for k in range(i, len(P)))
            for i in range(len(P))]


def positive_ray(P, a):
    # Bernstein coefficients after u = a + 10 t/(1-t), clearing (1-t)^n.
    n = len(P)-1
    B = [x * 10**i / comb(n, i) for i,x in enumerate(shift(P, a))]
    def prove(A, depth):
        if min(A) > 0:
            return 1, depth
        assert depth < 40
        L, R = [A[0]], [A[-1]]
        while len(A) > 1:
            A = [(x+y)/2 for x,y in zip(A, A[1:])]
            L.append(A[0])
            R.append(A[-1])
        a1,b1 = prove(L, depth+1)
        a2,b2 = prove(R[::-1], depth+1)
        return a1+a2, max(b1,b2)
    return prove(B, 0)


def check(n, K, limit):
    q = F(314159, 100000)
    eta = F(43215, 1000000)
    # Machin's identity with alternating series, then a Taylor sum.
    def atan(c,k):
        return sum(F((-1)**i, (2*i+1)*c**(2*i+1)) for i in range(k))
    assert 16*atan(5,6)-4*atan(239,3) > q
    assert eta * sum(q**j / factorial(j) for j in range(20)) > 1
    P, Q = poly(n, False), poly(n, True)
    assert Q[0] > 0
    print("Q positive from zero, leaves/depth", positive_ray(Q, F(0)))
    print("P negative from 9q/4, leaves/depth", positive_ray([-x for x in P], 9*q/4))
    A = shift(P, 2*q)
    assert A[0] > 0
    assert A[1] + sum(i*max(0,A[i])*(q/4)**(i-1) for i in range(2,len(A))) < 0
    ratio = (P[0] + K*eta*A[0])/Q[0]
    assert 0 < ratio < limit
    print(n, "neighbors", K, "ratio strictly below", limit)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check(5, F(49, 2), F(2828, 1000))
    check(6, 49, F(461, 100))
    check(7, 92, F(798, 100))
