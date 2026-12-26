from near import *
import sys,time
with tempfile.TemporaryDirectory() as d:
    hs=[round(K*x) for x in [1.06,1.04,1.01,1.08,1.07,1.05,1.02,1.10,1.03]]
    lib=setup(d,hs)
    print('start',hs,flush=True)
    t0=time.process_time()
    ret=lib.check(*map(int,sys.argv[1:]))
    print('cpu',time.process_time()-t0,'ret',ret)
    assert ret==0
