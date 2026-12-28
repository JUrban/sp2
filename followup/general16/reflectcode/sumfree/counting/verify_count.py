"""Exact tests with an allowance on every short line. Use Python with assertions."""

from pathlib import Path
import sys, json

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from check import Forms, run
from base import Q, PI, N, X, nonnegative, bilinear


class Count(Forms):
    def __init__(self, file):
        super().__init__(file)
        h = json.loads(Path(file).read_text())
        self.b = h["price"]
        self.a = h.get("low", 0)
        assert all(type(v) is int and v >= 0 for v in [self.a, self.b])

    def diagonal(self):
        for i, (l, h) in enumerate(
            [(1, Q(3, 2)), (Q(1, 4), Q(3, 8)), (Q(3, 8), Q(3, 4)), (Q(3, 4), 1)]
        ):
            U = self.one(X, int(i == 0)) + self.cheb(l, h)(X)
            if i:
                if i == 1:
                    v = self.feat(X, 0)
                    w = self.feat(4 * X, 1)
                    U += sum(
                        bilinear(self.block(0, 1, j), v, w) for j in range(self.p + 1)
                    ) + self.one(4 * X, 1)
                U += self.cheb(4 * l, 4 * h)(4 * X)
                U -= self.b + (self.a if i < 3 else 0)
            print("Diagonal", i, nonnegative(-U.reduce(), l, h), flush=True)

    def bound(self, t, l):
        assert t >= l >= 0
        C = self.F(0) + Q(self.G[0][0][0] + 2 * t * self.b + 2 * l * self.a, 2 * N)
        assert C > 0 and self.Q(0) > 0
        return (2 * PI / 5) ** 8 * self.Q(0) / C

    def summary(self):
        # The shared scalar check reports the value at zero counts.
        self.basic()
        self.diagonal()
        for m, v in [(5, 5), (7, Q(11, 2)), (9, Q(93, 16)), (11, Q(193, 32)), (13, Q(793, 128))]:
            if self.bound(0, 0) <= v:
                continue
            k = 0
            while k < 65535 and self.bound(k + 1, k + 1) > v:
                k += 1
            print("Circuit", m, "lines", k, "lower bound x 10^10", int(self.bound(k, k) * 10**10))
        if self.a:
            for n, l, d in [(103, 32, 503894), (56, 22, 552872), (18, 18, 595239)]:
                assert self.bound(n, l) > Q(d, 100000)
                print("Counts", n, l, "bound x 10^10", int(self.bound(n, l) * 10**10))
        else:
            for n, d in [(81, 500295), (46, 550221), (27, 581735)]:
                assert self.bound(n, n) > Q(d, 100000)


if __name__ == "__main__":
    F = Count(sys.argv[1])
    F.summary()
    if "--scalar" not in sys.argv:
        print(
            "Leaves",
            sum(
                run(F, t, 8 if "--fine" in sys.argv else 4, "--full" in sys.argv)
                for t in [*range(9), 12]
            ),
        )
