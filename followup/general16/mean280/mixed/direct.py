from flint import fmpq as Q, fmpq_poly as P, fmpq_mat
import sys, json
from pathlib import Path
from itertools import combinations_with_replacement

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "response"))
from verify import F, x, y, u
from subdivide import show, segment

C = [Q(232, 891), Q(27, 11), Q(1105, 81), Q(119, 3), Q(1139, 13), Q(3230, 33), Q(148580, 3861)]


def extract(path):
    doc = json.loads(Path(path).read_text())
    N = doc["scale"]
    matrices = [[[Q(0)] * 4 for _ in range(4)]]
    for coeff, row in zip(C, doc["G"], strict=True):
        M = [[Q(0)] * 4 for _ in range(4)]
        for w, (i, j) in zip(row, combinations_with_replacement(range(4), 2), strict=True):
            M[i][j] = M[j][i] = Q(int(w), N)
        assert M[0][0] == 1
        for a in range(1, 5):
            assert fmpq_mat([b[:a] for b in M[:a]]).det() > 0
        matrices.append([[c * coeff for c in r] for r in M])
    return matrices, int(doc["m"])


def check(path):
    A, m = extract(path)
    assert m == 3

    def g(t):
        return (1 + t / 2) ** m

    def V(t):
        return 1 - Q(53, 50) * t + Q(16, 25) * t**2 - Q(9, 25) * t**3

    r = P([0, 1])
    L, R = divmod((280 - r / 4) * g(r) ** 2 - F(A, r, r, 0 * r), r)
    assert not R
    print("diagonal", segment(L, Q(0), Q(1)))
    for i, d in enumerate((6 + 2 * u, 8 + 2 * u, 10 + 2 * u, 12 + u * (4 + 4 * (x + y)))):
        t = 1 - d / 8
        price = Q(2, 27) * t * (1 + t) ** 2 * (16 * t * t - 1) * (2 * t + 1) * (46 * t - 25)
        cost = g(x) * g(y) * ((1 - x) * (1 - y)) ** (2 + 2 * (i % 2)) * price
        show(cost - F(A, x, y, d) - (x + y) / 1000, "range " + str(i))
    a, b, c = 1 - x, 1 - x * y, 1 - x * y * u
    S = (
        g(c) * F(A, a, b, 4 + 2 * c)
        + y**2 * u**2 * g(a) * F(A, b, c, 4 + 2 * a)
        + u**2 * g(b) * F(A, c, a, 4 + 2 * b)
    )
    T = (
        g(a)
        * g(b)
        * g(c)
        * x**2
        * u
        * (V(b) * V(c) + y**3 * V(a) * V(c) + y**3 * u**3 * V(a) * V(b))
    )
    show(-S - T - (a + b + c * (1 - c)) * g(c) / 1000, "cyclic")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check(Path(__file__).with_name("data.json"))
