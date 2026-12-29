import numpy as np
from collections import Counter
import check, os

if not os.path.exists("init.npz"):
    d = np.array(
        [(int(check.label(a, u) == (0, 0)), *u) for a, u in check.points(4)], dtype=np.int16
    )
    l = d[d[:, 0] == 1, 1:]
    qs = d[d[:, 0] == 0, 1:]
    r = np.array([v for a, v in check.points(2)], dtype=np.int16)
    np.savez("init.npz", r=r, l=l, qs=qs)
globals().update(np.load("init.npz"))
h = np.array([3] + [1] * 7 + [2] + [0] * 7, dtype=r.dtype)
u, v = r[r @ h == 10]
assert np.array_equal(u + v, h)
p = l[l @ h == 12]
q = qs[qs @ h == 10]
a = q @ p.T == 12
b = (h - q) @ p.T == 12
x = a.sum(axis=1)
y = b.sum(axis=1)
e = np.vstack([u, p[p @ u == 8] - u])
f = np.vstack([v, p[p @ v == 8] - v])
if __name__ == "__main__":
    print("frames", e.shape, f.shape)
    assert np.array_equal(e @ e.T, np.eye(16) * 8) and np.array_equal(f @ f.T, np.eye(16) * 8)
    assert np.all(abs(e @ f.T) == 2)
    print("missing", len(p), "common", len(q))
    print("multiplicity X,Y,U")
    count = Counter(map(tuple, np.c_[x, y, q @ u].tolist()))
    for key, num in sorted(count.items()):
        print(key, num)
    assert len(p) == 30 and len(q) == 8190
    assert set(x + y) == {2, 4}
    assert np.array_equal(x + y == 4, np.isin(q @ u, [2, 8]))
