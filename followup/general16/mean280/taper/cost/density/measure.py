import addon
import numpy as np
from pathlib import Path
import sys

G = Path(__file__).resolve().parents[4]
file = G / "tapered" / "fit.npz"
a = np.load(file)
sys.path.insert(0, str(G / "tier"))
from profile import extract

u, m = extract(file)
w = np.maximum(0, 1 - u[:, None] / np.array(addon.ids)[None, :, 0])
K = m @ w
A = m @ (w * (1 - w))
print("N", K, "A", A)
for j in [0, 0.5, 1.0]:
    for q, b in [(0.2, 0), (0.4, 0), (0.8, 0), (1.2, 0), (1.6, 0), (2.0, 0), (1, 1)]:
        addon.activate([[h, q, 0, 0, j, N, b] for h, N in addon.ids])
        E = a["dx0"] @ addon.tri(float(a["T"]) - 1, a["x0"]) * 65535 * 100 * 500
        print(j, q, b, (E / K).round(2))
