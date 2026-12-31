"""Positive corrections and a tangent at the constant harmonic."""

from six import *
from series import pairs, angular_data, radial_sampling, project, last

N = len(points)
indices = range(N)
t = [0, 2, 417, 280, 2, 0]
linear = [-46976, -12476, 870, 848, -41095, -276494]
charge = 346376
weight = [285, 579, 7713, 6319, 382, 84]


def matrix(L):
    return [[L[max(i, j), min(i, j)] for j in indices] for i in indices]


def positive(L):
    a = matrix(L)
    for k in indices:
        assert a[k][k] > 0, (k, a[k][k])
        for i in range(k + 1, N):
            m = a[i][k] / a[k][k]
            for j in range(k + 1, i + 1):
                a[i][j] -= m * a[j][k]


def verify():
    P, err = angular_data()
    G = radial_sampling()
    assert all(G[0, i, i] > R(".00002") for i in indices)
    assert all(x < R("1e-21") for x in err)
    # The omitted angular tail costs at most N * 50000 * 10^(-21) per input.
    L = [R("1e-12")] * N
    Pstar = [{ij: P[ij][d] for ij in pairs} for d in range(last + 1)]
    data = json.loads((here / "angles.json").read_text())
    assert len(data) == 153
    for j, M in enumerate(data):
        T = dict(zip(pairs, map(ball, M), strict=True))
        positive(T)
        for i in indices:
            L[i] += T[i, i]
        for d, S in project(G, j).items():
            if d >= len(data):
                continue
            for ij in pairs:
                Pstar[d][ij] += T[ij] * S[ij]
    for d, A in enumerate(Pstar[: len(data)]):
        positive(A)
    # Use scalar sampling on each input separately above the optimized degrees.
    for d in range(len(data), last + 1):
        S = project(G, d)[d]
        for i, row in enumerate(matrix(Pstar[d])):
            assert S[i, i] > 0
            L[i] += sum(abs(u) * v for u, v in zip(row, weight)) / weight[i] / S[i, i]
    M = matrix(Pstar[0])
    c = [2 * sum(u * v for u, v in zip(row, t)) / ball(r) for row in M]
    cost = sum(x * y for x, y in zip(c, t)) / 2
    print("tangent", *[float(x) for x in c])
    print("cost", float(cost))
    print("charges", *[float(y) for y in L])
    print("combined", *[float(x - y * ball(w)) for x, y, w in zip(c, L, selector)])
    assert all(x - y * ball(w) > h for x, y, w, h in zip(c, L, selector, linear, strict=True))
    assert cost < charge
    return c, cost, L


if __name__ == "__main__":
    assert __debug__
    verify()
    print("PASS")
