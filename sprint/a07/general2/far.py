from flint import fmpq as Q, arb, ctx
import numpy as np
from pathlib import Path
import tempfile,subprocess,ctypes,sys
K=8192;N=100000
ctx.prec=100
pi=arb.pi()
def lower(x):return int(x.lower().floor().fmpz())
def upper(x):return int(x.upper().ceil().fmpz())
def cost(i):
 x=arb(Q(i,K))
 return upper(10**8*(x.acos()-x*(1-x*x).sqrt())/4)
def run(target,low,i0=2,i1=8,lim=1000000):
 with tempfile.TemporaryDirectory() as d:
    p=d+'/far.so'
    subprocess.run(['c++','-std=c++17','-O3','-fPIC','-shared',Path(__file__).with_name('far.cpp'),'-o',p],check=True)
    lib=ctypes.CDLL(p).check
    lib.argtypes=[np.ctypeslib.ndpointer(np.int32,flags="C_CONTIGUOUS")]*2+[ctypes.c_int]*5
    cs=np.array([lower(10**9*(2*pi*k/N).cos()) for k in range(N//2+1)],dtype=np.int32)
    co=np.array([cost(k) for k in range(K+1)],dtype=np.int32)
    ret=lib(cs,co,lower(10**8*pi/4)-target,low,i0,i1,lim)
    print('fail',ret)
    assert ret==0
if __name__=='__main__':run(*map(int,sys.argv[1:]))
