"""Verify the nine-site and larger witnesses. Supply one JSON file per run."""

from rad import Code, TRI, PAIR, Q
from verify import Forms, bern, certify
from functools import lru_cache
from itertools import product
import sys, time


def cycles(typ):
    for a, b, c in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
        order = (a, b, c)
        yield tuple(typ[i] for i in order), tuple(order.index(i) for i in range(3)), order


class Test(Code, Forms):
    rad_deg = 17

    @lru_cache(None)
    def tri(self, typ):
        return sum(self.angle(u, False).permute(*inv) for u, inv, _ in cycles(typ)).reduce()

    def cyclic(self, typ, idx):
        H = self.tri(typ)
        for u, inv, (a, b, c) in cycles(typ):
            lo = 2 * (idx[a] + idx[b]) - idx[c] + 7
            t = self.share(*u)
            if t:
                H += t * self.radial(u[2], lo).permute(*inv)
        return H.reduce()

    def run(self, typ, cyclic, full=False):
        start = time.time()
        norig = leaves = 0
        if not cyclic:
            A = self.angle(typ, True)
        d = 8 if cyclic else 4
        for idx in product(range(d), repeat=3 if cyclic else 2):
            if not full and any(
                idx[i] > idx[i + 1] and typ[i] == typ[i + 1] for i in range(len(idx) - 1)
            ):
                continue
            box = tuple((1 + Q(j, d), 1 + Q(j + 1, d)) for j in idx)
            if cyclic:
                A = self.cyclic(typ, idx)
            else:
                box += ((0, 1),)
            norig += 1
            a = bern(A, box, self.scale)
            leaves += certify(a, box)
        print(
            "Cycle" if cyclic else "Pair",
            typ,
            norig,
            leaves,
            round(time.time() - start, 2),
            flush=True,
        )
        return leaves


if __name__ == "__main__":
    F = Test(sys.argv[1])
    full = "--full" in sys.argv
    names = [(typ, False) for typ in PAIR] + [(typ, True) for typ in TRI]
    tests = list(map(int, [s for s in sys.argv[2:] if s != "--full"]))
    if not tests:
        F.check()
        tests = list(range(len(names)))
    print("Checked", sum(F.run(*names[i], full) for i in tests), "leaves", flush=True)
