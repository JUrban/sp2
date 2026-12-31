import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "record"))
from directional import read
from fractions import Fraction as Q
from independent import slope, projected


def caps(path):
    N, C, T, Z = read(path)
    print(path)
    q = 0
    d = 100000
    for t, h in zip(T, Z):
        S = sum(h.values())
        for mesh, configs in [
            (64, ((i, e, projected(e, i, N - 2)) for i in range(-30, 23) for e in [16, 64, 256])),
            (128, ((i, *slope(i)) for i in range(-75, -3))),
        ]:
            for i, e, b in configs:
                if abs(t * mesh - i * C) >= C:
                    continue
                q += 1
                val = Q(
                    (N - 2) * sum(w * max(C + (u + v - C) * e, 0) for (u, v), w in h.items()), C * S
                )
                d = min(d, b - val)
                assert val <= b, (mesh, i, e, t, b, float(val))
    print("ramp checks", q, "least slack", float(d))


for p in sys.argv[1:]:
    caps(p)
