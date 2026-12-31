from solve import *
from pathlib import Path

f, x, data = read(sys.argv[1], int(sys.argv[2]))
if os.getenv("NOFEES"):
    f.rules = np.zeros((1, 5))
    f.fees = np.zeros(1)
if os.getenv("SMALL"):
    ii = (f.fees > 1.0e-10) | (f.rules[:, 2] < 2)
    if ii.any():
        f.fees = f.fees[ii]
        f.rules = f.rules[ii]
if os.getenv("RESET"):
    x = np.minimum(0.5, x)
    for y in f.F:
        if len(y) > 2:
            y[-2:] = 0.0
x = unique(x)
print(f.size, len(f.rules), f.F[0].shape, len(f.b), x.shape)
z = fit0 = f.grid(82)
g = f.refine(z[:600], 26)
d = max(abs(z[:, 3] - f.linear(z[:, :3])))
d1 = max(abs(g[:, 3] - f.linear(g[:, :3], full=True)[0]))
print("peak", z[0], "discrepancies", d, d1, flush=True)
assert d < 2.0e-4 and d1 < 1.0e-8
x = unique(np.vstack([x, g[:, :3], z[:70, :3]]))
iterate(
    f,
    x,
    sys.argv[3],
    int(os.getenv("COUNT", "22")),
    float(os.getenv("STEP", ".37")),
    int(os.getenv("K", "13")),
    None,
    int(os.getenv("LIMIT", "500")),
    None,
    int(os.getenv("GRID", "140")),
    float(os.getenv("FRACTION", ".91")),
)
