from solve import *
from pathlib import Path

f, x, data = read(sys.argv[1], int(sys.argv[2]))
add = []
# Allow all signs and several inclinations for the wider cap.
for l in [16, 64]:
    for j in range(-l + 1, l // 2 + 1):
        for p, q in [(-1.0, -1.0), (-1.0, 1.0)] + ([(1.0, 1.0)] if j <= 1 else []):
            add.append((l, j, 15, p, q))
for j in range(-16, 9):
    for p, q in [
        (-1.0, -0.625),
        (-1.0, 0.75),
        (-1.0, 0.5),
        (-1.0, 0.25),
        (1.0, -0.75),
        (1.0, -0.5),
        (1.0, 0.75),
    ]:
        add.append((16, j, 15, p, q))
if os.getenv("CONTROL"):
    add = []
if add:
    f.rules = np.vstack([f.rules, np.array(add)])
    f.fees = np.r_[f.fees, np.zeros(len(add))]
x = unique(np.vstack([x, data["z"][:, :3]]))
print(f.size, len(f.rules), f.F[0].shape, len(f.b), x.shape)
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
