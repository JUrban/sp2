"""Upper sum for weighted negative parts of sin(pi * z), z=a(3u-u^3)/2."""
from math import isqrt

if not __debug__:
    raise RuntimeError("Enable assertions")


def upper_sum(M=100,N=200):
    # Cell denominators M in a, N in u.  z has denominator d.
    d = 2*M*N**3
    scale = 10**12
    def phase(j):
        return max(0,3*j*N**2-j**3)
    cells = []
    for j in range(isqrt(3*N*N)+1):
        a,b = sorted((phase(j),phase(j+1)))
        if j < N:
            # Integral of 2u/(3-u^2) at most width times right value.
            w = -(-2*(j+1)*scale//(3*N*N-(j+1)**2))
        else:
            w = -(-scale//j)
        cells.append((a,b,w))
    worst = 0
    for i in range(M,8*M):
        subtotal = 0
        for a,b,w in cells:
            lo,hi = i*a,(i+1)*b
            # Twice the distance from the left endpoint to first center at or to right.
            pos = (3*d-2*lo)%(4*d)
            twice = min(4*d-pos,max(0,pos-2*(hi-lo)))
            subtotal += w*max(0,d*d-twice*twice)
        cost = -(-subtotal//(d*d)) - (-123*M*scale//(1000*i))
        worst = max(worst,cost)
    return worst


if __name__ == "__main__":
    print(upper_sum())
