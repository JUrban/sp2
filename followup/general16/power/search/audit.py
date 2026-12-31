"""Cross-check numerical implementations. No checking of inequalities in this file."""

from itertools import product, combinations_with_replacement
from sweep import *

f = start("initial", 17, 16)
f.prep()
rng = np.random.default_rng(42)
# Include nontrivial radius slopes in both families of positive kernels.
f.b += rng.random(len(f.b)) * 1.0e-6
for k, a in enumerate(f.F[:15]):
    a[-3 * NR :] += rng.normal(size=a[-3 * NR :].shape) * 0.002
s = np.array([0.0, 0.3, 0.8])
t = np.unique(
    np.r_[-1.0, -0.875, -0.65, -0.48, -0.32, -0.05, -0.01, 0.18, 0.4, 0.5, T(s[:, None], s).ravel()]
)
X = np.array([a + b for a in combinations_with_replacement(t, 3) for b in product(s, repeat=3)])
X = X[feasible(X)]
cost = np.empty(len(X))
for i in range(0, len(X), 2000):
    a, d = f.values(X[i : i + 2000])
    cost[i : i + len(d)] = a * (f.N - 1) ** 2 / np.clip(d, 0.4, 30.0)
Y, b = grid(f, s, aa=t)
a, d = f.values(Y)
v = a * (f.N - 1) ** 2 / np.clip(d, 0.4, 30.0)
print("individual", len(Y), "relative error", np.max(abs(v - b) / np.maximum(1.0, abs(b))))
assert np.allclose(v, b, rtol=1.0e-10, atol=2.0e-6)
print("maximum", len(X), "values", b[0], cost.max())
assert abs(b[0] - cost.max()) < max(1.0, abs(cost.max())) * 1.0e-10
Z = np.vstack([Y, X[rng.choice(len(X), 200)]])
y = f.values(Z)[0]
for k in [(1, 0, 2), (2, 0, 1)]:
    A = Z[:, list(k) + [j + 3 for j in k]]
    assert np.allclose(f.values(A)[0], y, rtol=1.0e-9, atol=1.0e-13)
print("symmetries checked", len(Z))
a, d, P, Q, G = f.values(Z, True)
x, j = f.rates()
A = np.column_stack([P * x, Q * j, *G])
u = rng.normal(size=A.shape[1])
t = 0.002
v = (f.move(u, t).values(Z)[0] - f.move(u, -t).values(Z)[0]) / (2 * t)
print("directional derivative relative error", np.max(abs(v - A @ u)) / np.max(abs(v)))
assert np.max(abs(v - A @ u)) < np.max(abs(v)) * 1.0e-8
