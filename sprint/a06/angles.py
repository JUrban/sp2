"""Interval arithmetic for angular multiplication at odd Levenshtein angles."""
import importlib.util
from pathlib import Path
from flint import arb, ctx

if not __debug__:
    raise RuntimeError("Enable assertions")
HERE = Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location('a03verification', HERE.parent/'a03'/'verify.py')
a03 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(a03)


def square(n,k,u):
    """Coefficients of R^2 in H_l, using dimension n+2 linearization."""
    A, B, D = [arb(1)], [arb(1)], [arb(1)]
    for j in range(2*k):
        A.append(A[-1]*(n+j)*2/(n+2+2*j))
        B.append(B[-1]*(n+2*j)/(2+2*j))
        D.append(D[-1]*(j+1)*(n+2+2*j)/((n+j)*(n+2*j)))
    terms = [arb(1),1+u,u]
    x = [arb(0)]*(2*k+1)
    for a in range(3):
        i = k-a
        for b in range(a+1):
            j = k-b
            weight = terms[a]*terms[b]*(1+(a!=b))
            for l in range(abs(i-j),i+j+1,2):
                q = (i+j+l)//2
                x[l] += weight*A[q]*B[q-i]*B[q-j]*B[q-l]
    for j in range(2*k,-1,-1):
        x[j] *= D[j]
        if j+2 <= 2*k:
            x[j] += x[j+2]
    return x


def base(n,k,s,sq):
    """Coefficients of R^2/(t-s) in H_l by long division."""
    F = [arb(0)]*(2*k+2)
    for j in range(2*k,0,-1):
        F[j-1] = ((n+2*j-2)*(sq[j]+s*F[j])-(n+j-2)*F[j+1])/j
    assert all(x>0 for x in F[:-2])
    return F[:-2]


def root(n,k,u,s_guess):
    """Newton to locate s, then bracket leading minors at both sides."""
    s = s_guess
    a = u*k/(n+2*k-2)
    coefs = []
    for j in range(1,k):
        d = 2*j+n-2
        w = arb(n-2)/(d*(d+2))
        if j == k-1:
            w += a
        coefs.append((w,arb(j*(j+n-2))/(d*d)))
    for _ in range(ctx.prec.bit_length()-3):
        p,q,r,t = arb(1),s+arb(1)/n,arb(0),arb(1)
        for w,z in coefs:
            p,q,r,t = q,(s+w)*q-z*p,t,(s+w)*t+q-z*r
        s = (s-q/t).mid()
    delta = arb(2)**(-(80+4*k))
    return a03.jacobi(n,k,0,u,s-delta,s+delta)


def angle(row):
    n,k = map(int,(row['dimension'],row['degree']))
    assert row['parity']=='0'
    ctx.prec = 200+7*k
    u = arb(row['u'])
    s = root(n,k,u,arb(row['left']))
    sq = square(n,k,u)
    F = base(n,k,s,sq)
    return n,k,u,s,sq,F


def mult(n,F):
    """Multiply by t using the H basis."""
    return [F[1]]+[(l*F[l-1]+(n+l-2)*F[l+1])/(n+2*l-2)
                    for l in range(1,len(F)-1)]+[
            F[-2]*(len(F)-1)/(n+2*len(F)-4),
            F[-1]*len(F)/(n+2*len(F)-2)]
