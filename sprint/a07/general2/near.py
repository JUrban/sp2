from far import *
N=1024
A=10**8
def cap(i,h):
 if i>=h:return 0
 x=arb(Q(i,K));y=arb(Q(h,K))
 return upper(A/4*(y*y*(x/y).acos()-x*(y*y-x*x).sqrt()))
def setup(d,hs,extra=[]):
 global cache,lib
 p=d+'/near.so'
 subprocess.run(['c++','-std=c++17','-O3','-fPIC','-shared',Path(__file__).with_name('near.cpp'),'-o',p,*extra],check=True)
 lib=ctypes.CDLL(p)
 cs=np.array([lower(A*(2*pi*k/N).cos()) for k in range(N+1)],dtype=np.int32)
 co=np.array([[cap(k,h) for k in range(2*K)] for h in hs],dtype=np.int32)
 se=np.array([[upper(A*pi*Q(h*h*j,4*K*K*N)) for j in range(N+1)] for h in hs],dtype=np.int32)
 cache=cs,np.array(hs,dtype=np.int32),co,se
 ptr=np.ctypeslib.ndpointer(np.int32,flags="C_CONTIGUOUS")
 lib.init.argtypes=[ptr,ctypes.c_int,ptr,ptr,ptr]
 lib.init(cs,len(hs),*cache[1:])
 return lib
