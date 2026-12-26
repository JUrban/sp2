"""Numerical cross-check of theta.md by a direct 16D Hankel transform.

This script illustrates a hand proof. All quadrature is nonrigorous.
Install mpmath, numpy, scipy. No stored certificate or search is used.
"""
from functools import lru_cache
from math import factorial
from mpmath import mp
import numpy as np
from numpy import pi
from scipy.special import jv, roots_legendre

mp.dps=105

def theta(z):
    q=mp.expjpi(z)
    a=16*q*mp.fsum(q**(n*(n+1)) for n in range(18))**4
    b=(1+2*mp.fsum(q**(n*n) for n in range(1,21)))**4
    c=(1+2*mp.fsum((-q)**(n*n) for n in range(1,21)))**4
    return a,b,c

def psi(a,b,c,ell):
    return (-(a+b)*ell-2*c)/(a*b*c*c)

def regular_g(t):
    if t<mp.mpf('.055'):
        return 0.
    if t<1:
        a,b,c=theta(1j/t)
        ans=t**6*psi(c,b,a,mp.log(c/b))
    else:
        a,b,c=theta(1j*t)
        ans=psi(a,b,c,mp.log(a/b))
    if t>2:
        L=mp.log(16)
        ans-=(mp.pi*t-L-2)*mp.exp(mp.pi*t)/16+2*(mp.pi*t-L)+mp.mpf('.5')
    return float(mp.re(ans))

def regular_f(t):
    if t<mp.mpf('.015'):
        return 0.
    if t<.5:
        a,b,c=theta(-mp.mpf('.5')+1j/(4*t))
        U,V=mp.re(c),mp.im(c)
        ans=64*t**6*(V-U*mp.arg(c))/(V**2*(U**2+V**2))
    else:
        a,b,c=theta(mp.mpf('.5')+1j*t)
        ans=-1j*psi(c,b,a,mp.log(c/b)+2j*mp.pi)
    if t>1:
        ans-=mp.pi*mp.exp(2*mp.pi*t)/64-mp.pi/2
    return float(mp.re(ans))

def panels(intervals,n):
    t,w=roots_legendre(n)
    d=np.diff(intervals)[:,None]/2
    return (intervals[:-1,None]+d*(t+1)).ravel(),(d*w).ravel()

@lru_cache(None)
def kernel(fn):
    t,w=panels(np.array([0,.04,.12,.25,.5,1,2,4,8,16,24.]),38)
    return t,w*np.array([fn(mp.mpf(x)) for x in t])

def lap(fn,s):
    t,w=kernel(fn)
    return np.exp(-pi*np.asarray(s)[...,None]*t)@w

def g(s):
    s=np.asarray(s)
    v=4*np.sin(pi*s)**2*lap(regular_g,s)
    L=np.log(16)
    for k,A,B in [(0,2,.5-2*L),(1,1./16,-(L+2)/16)]:
        u=s-k
        v+=4*pi*np.sinc(u)**2*np.exp(-2*pi*u)*(A+(2*pi*A+B)*u)
    return v

def f(s):
    s=np.asarray(s)
    v=-2*np.sin(pi*s/2)*lap(regular_f,s)
    for k,A in [(0,-pi/2),(2,pi/64)]:
        u=s-k
        v-=(-1)**(k//2)*A*np.sinc(u/2)*np.exp(-pi*u)
    return v

def transform(vals,r):
    # Integrate the radial input from 0 to 20, resolving the oscillations.
    x,w=panels(np.linspace(0.,20.,171),30)
    a=w*vals(x*x)
    return np.array([a@(x**15)*(2*pi**8/factorial(7)) if y==0
        else 2*pi/y**7*(a@(x**8*jv(7,2*pi*x*y))) for y in r])

if __name__=="__main__":
    s=np.array([0,.12,.57,1,1.51,2,2.4,3.8,4,4.7,5,6,6.8,7.1,8,9,10,11,12,16,21,30])
    v,g0=f(s),g(s)
    a,b=transform(g,s**.5),transform(f,s**.5)
    print("Squared radius      f           Hankel(g)         g          Hankel(f)")
    for r in zip(s,v,a,g0,b):
        print('%6.2f       % .6e   % .6e   % .6e   % .6e'%r)
    print('Max absolute discrepancies',np.max(abs(v-a)),np.max(abs(g0-b)))
    print('Ratio f(0) / g(0)',v[0]/g0[0])
