from solve import *

fit, x, info = read(sys.argv[1])
print("degree", len(fit.F) - 1, "h", width, "n", fit.size, flush=True)
z = fit.grid(133, np.r_[-1 / np.arange(2, 20), np.linspace(0.5, cap, 16)])
v = fit.refine(z[:600], 0)
dev = max(abs(z[:, 3] - fit.linear(z[:, :3])))
dev1 = max(abs(v[:, 3] - fit.linear(v[:, :3], full=True)[0]))
print("discrepancies", dev, dev1, "max grid", z[0], flush=True)
v = fit.refine(z[:600], 80)
v0 = fit.linear(v[:, :3])
v1 = fit.linear(v[:, :3], full=True)[0]
print("refined", v0.max(), v[v0.argmax()], max(abs(v1 - v[:, 3])), flush=True)
assert dev < 0.0005 and dev1 < 1.0e-9 and max(abs(v1 - v[:, 3])) < 1.0e-9
