"""Cross-check both coefficient transports against exact rational test polynomials."""
from fractions import Fraction as Q
from math import comb
from sys import path

from flint import fmpq
from higher import HIGH, R, ctx, scaled, restrict, apply_euler
path.insert(0,str(HIGH))
import contract

if not __debug__:
    raise RuntimeError("Enable assertions")


def project(n, monomials):
    """Expand monomials by repeated multiplication by t over the rationals."""
    length = len(monomials)
    result = [Q(0)]*length
    basis = [Q(1)] + [Q(0)]*(length-1)
    for c in monomials:
        result = [x+c*y for x,y in zip(result,basis)]
        basis = [((basis[j-1]*j if j else 0)
                  +(basis[j+1]*(j+n-2) if j+1 < length else 0))/(2*j+n-2)
                 for j in range(length)]
    return result


def compare(actual, exact):
    assert len(actual) == len(exact)
    prec = ctx.prec
    ctx.prec = 1024
    for value,target in zip(actual,exact):
        assert value.contains(fmpq(target.numerator,target.denominator))
    ctx.prec = prec


def sample(m, degree):
    # (1+t)^degree in dimension m+4. The contraction factor is rational.
    c = [Q(comb(degree,j)) for j in range(degree+1)]
    seed = project(m+4,c)
    original = [R(x.numerator)/x.denominator for x in seed]
    separate = original[:]
    for n in (m+4,m+2):
        original = contract.lower(n,original)
        separate = restrict(n,separate)
        reference = project(n-2,c)
        compare(original,reference)
        compare(separate,reference)
    exact_euler = project(m,[i*x for i,x in enumerate(c)])
    compare(contract.euler(m,original),exact_euler)
    compare(apply_euler(m,separate,R(1)),exact_euler)
    h = (R(1000)/997).log()
    contracted = project(m,[Q(997,1000)**j*x for j,x in enumerate(c)])
    values,order,_ = contract.contract(m,original,h,132)
    compare(values,contracted)
    compare(scaled(m,separate,h),contracted)
    print("PASS dimension",m,"degree",degree,"a36 Taylor order",order)


if __name__ == "__main__":
    ctx.prec = 196
    for n in (6,7,31,4097,6400,8192,10000,11000,12288):
        for d in (23,32):
            sample(n,d)
