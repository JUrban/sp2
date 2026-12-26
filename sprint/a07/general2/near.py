from far import *
N=2048
A=10**8
from directed import tables
def setup(d,hs,extra=[]):
 global cache,lib
 p=d+'/near.so'
 subprocess.run(['c++','-std=c++17','-O3','-fPIC','-shared',Path(__file__).with_name('near.cpp'),'-o',p,*extra],check=True)
 lib=ctypes.CDLL(p)
 cache=tables(N,A,hs)
 ptr=np.ctypeslib.ndpointer(np.int32,flags="C_CONTIGUOUS")
 lib.init.argtypes=[ptr,ctypes.c_int,ptr,ptr,ptr]
 lib.init(cache[0],len(hs),*cache[1:])
 return lib
