"""Diagnostic at powers of the lattice scale. No proof uses the floats."""

from pathlib import Path
import numpy as np
import sys

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parents[2]))
from card import C

sys.path.insert(0, str(here.parents[1] / "elastic/full"))
import route

B = route.counts()
s = np.arange(2, 64)
m = np.array([B.get(i, 0) for i in s])
d = np.array([B[2 * i] for i in s])
F = np.where(s % 2 == 0, (d - m) / 135, 0)
G = np.where(s % 2, d / 120, 0)
c = 45 / 128
a = np.unique(np.r_[np.arange(800, 2501) / 1000, 4 / 3])
y = C((a[:, None] * s).flatten()).reshape(len(a), len(s))
z = c + y @ m
f = y @ F
g = y @ G
print("Scaled G/B with common masses, real 1,9,256 and formal label counts")
print("       n       nonsingular       a        min ratio     ratio at a=4/3")
for r in [1, 9, (7 + np.sqrt(145)) / 2, 10, 12, 16, 256]:
    q = 120 if r == 256 else r - 1
    t = (z + g * q + f * (r - q - 1)) * a**8 / (c * r)
    i = t.argmin()
    print(
        "%10.6f       %10.6f      %.5f      %.8f      %.8f"
        % (r, q, a[i], t[i], t[np.where(a == 4 / 3)[0][0]])
    )
