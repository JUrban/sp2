from drl import *

fn, g, step, n, rel, out = sys.argv[1:7]
s = Scheme()
g = float(g)
step = float(step)
n = int(n)
rel = float(rel)
r = np.load(fn)
V = r["V"]
st = float(r["step"])
oldg = float(r["g"])
d = DR(s, oldg)
d.x[:] = r["x"]
U = d.affine(V, st)
Q = d.project(2 * U - V) - (2 * U - V)
Q[0] *= oldg / g
U[0] *= g / oldg
V = U + Q * step / st
D = DR(s, g)
D.x[:] = d.x
D.iterate(n, step, rel, log=max(30, n // 100), out=out, V=V)
