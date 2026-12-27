"""Numerically propose, then check, integral coefficients for a contact estimate.

Example: python -B angle_search.py proposed.json --endpoint 5.95 --degree 49
SciPy and NumPy are needed for discovery only. Use e.g. angle_check.py for proof.
"""
import argparse
from fractions import Fraction as Q
import json
from math import comb, factorial
from pathlib import Path
from contact_search import search
from even_check import polynomials, positive_ray, evaluate

def propose(endpoint,d):
    if not 4 < endpoint <= 6 or not d%2:
        raise ValueError('require 4 < endpoint <= 6 and odd degree')
    v,z=search(d,4,float(endpoint),1.e-6)
    print('target', endpoint,d,v)
    x=4*endpoint
    r,m=x.numerator,x.denominator
    e=sum(Q(8**i,factorial(i)) for i in range(50))
    for j in range(10,65):
        ints=[round(u*2.**j) for u in z]
        p,h=polynomials(ints)
        q=[-sum(comb(j,i)*p[j]*r**(j-i)*m**(d-j) for j in range(i,d+1)) for i in range(d+1)]
        if h[0]<=0 or evaluate(p,16)<=0:
            continue
        try:
            t1,t2=positive_ray(h),positive_ray(q)
        except ArithmeticError:
            continue
        b=(h[0]*Q(3141592653589793,2*10**15)**8/16-p[0])*e/evaluate(p,16)
        if b>0 and float(b)>v-.005:
            print('power',j,'subdivision',t1,t2,'lower bound in millionths',b*10**6//1)
            return ints
    raise RuntimeError('No matching rounding')

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    p.add_argument('--endpoint',type=Q,default=Q(119,20))
    p.add_argument('--degree',type=int,default=49)
    w=p.parse_args()
    w.out.write_text(json.dumps(propose(w.endpoint,w.degree))+'\n')
