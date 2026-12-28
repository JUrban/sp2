from mult import *

m = sys.argv[1]
s = Multi([int(k) for k in m])
g, step, rel = map(float, sys.argv[2:5])
src = sys.argv[5]
dest = sys.argv[6]
n = int(sys.argv[7])
r = np.load(src + ".npz")
V = r["V"]
st = float(r["step"])
oldg = float(r["g"])
d = Move(s, oldg)
d.x[:] = r["x"]
U = d.affine(V, st)
Q = d.project(2 * U - V) - (2 * U - V)
Q[0] *= oldg / g
U[0] *= g / oldg
V = U + Q * step / st
D = Move(s, g)
D.x[:] = d.x
D.iterate(n, step, rel, log=max(30, n // 100), out=dest, V=V)
