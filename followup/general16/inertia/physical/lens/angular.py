"""Lower bound for the signed angular form by completing squares."""

from common import L, R, band, ctx
from origin import coeffs
from sampling import Jmax, bounds


def evaluate(report=True):
    K = bounds()
    mat = coeffs()
    ctx.prec = 250
    M = [sum(m * w * w * x ** (2 * i) for s, m, w, x in band()) for i in range(L)]
    ratios = [(v / M[0]).sqrt() for v in M]
    assert all(v > 0 for v in ratios)
    print("first RMS factors", *[float(x) for x in ratios[:6]])
    tail = R("1e-12") + 2 * sum(abs(v) for row in mat.values() for v in row[Jmax + 1 :])
    assert tail * K[0] < R("1e-6")
    # Each absolute moment in the residual is linearized by a prescribed ratio.
    costs = [R(0)] * L
    costs[0] += R("1e-6")
    for d, k in enumerate(K):
        u = [mat[i, 0][d] for i in range(L)]
        first = sum(abs(v) * t for v, t in list(zip(u, ratios))[1:])
        if u[0] > first:
            pivot = u[0]
            dif = R(0)
        else:
            assert u[0] <= first or first + R("1e-30") > u[0]
            pivot = first + R("1e-30")
            dif = pivot - u[0]
        assert pivot > 0 and dif >= 0
        if not d:
            assert dif.is_zero()
            base = [v / pivot.sqrt() for v in u]
            score = sum(w * m * sum(v * x**i for i, v in enumerate(base)) for s, m, w, x in band())
        parts = [R(0)] * L
        parts[0] += k * dif
        for i in range(1, L):
            for j in range(1, i + 1):
                y = mat[i, j][d] if i + j < L else 0
                t = y - u[i] * u[j] / pivot
                if i == j:
                    if not t > 0:
                        parts[i] += k * abs(t)
                else:
                    v = abs(t) * k
                    parts[i] += v * ratios[j] / ratios[i]
                    parts[j] += v * ratios[i] / ratios[j]
        costs = [a + b for a, b in zip(costs, parts)]
        loss = sum(v * w for v, w in zip(parts, M)) / M[0]
        if report and not loss < 0.005:
            print(d, "pivot", float(pivot), "loss", float(loss))
    penalty = sum(v * w for v, w in zip(costs, M))
    assert penalty < 49 * M[0]
    print(
        "degree zero mean",
        float(score),
        "raw lower bound",
        float(score**2 / M[0]),
        "cost",
        float(penalty / M[0]),
    )
    print("cost distribution", *[round(float(x * y / M[0]), 7) for x, y in zip(costs, M)][:15])
    return score, penalty, M[0], base, costs


if __name__ == "__main__":
    assert __debug__
    evaluate()
