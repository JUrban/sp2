from common import *
from radial import charge
vectors={
  20: [-2043287469, -4497948, 29392, -14866683, -1830624019, 392659678, 162039633, -47268749, -338514047, 261093925, -24353991, -4868570, 10859214, -9914115],
 200: [-20073958047, -28657821, -23081686, -118799480, -18184885828, 3814493654, 1658367014, -327037152, -3367985438, 2517648645, -260302614, 31794226, -623066, -58059192],
}
def intercept(slope,floors):
    c=[Q(i,10**14) for i in vectors[slope]]
    for j in range(4):charge(j,c,sum(floors[j:],Q(0))+(slope if j<3 else 0))
    C=10**6*(theta-dot([a-b for a,b in zip(z,c)],As[0].inv())/2)
    print('radial line',slope,float(C))
    return C
