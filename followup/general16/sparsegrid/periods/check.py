"""Direct integer transforms of the nine period-cell certificates."""

from fractions import Fraction
from pathlib import Path
import sys

import numpy as np
from space import B, bits, check, classify, closure, grid, index, integral, label

here = Path(__file__).resolve().parent / "data"
POS = {"3c", "4e", "4h"}
NEG = {"3a", "4f", "4g"}


ratios = {
    "3a": Fraction(769156173824, 3031790369),
    "4f": Fraction(49215727616, 193060157),
    "4g": Fraction(5521982464, 21729157),
}


def digits(s):
    v = np.array(list(map(int, s)), dtype=np.int32)
    check(int(v.max()) < 4)
    return v


class Cell:
    def __init__(self, J):
        # Dual lows run through W. Its increasing enumeration is linear.
        self.W = np.where(np.isin(label, J))[0].astype(np.int32)
        h = len(self.W)
        d = len(J).bit_length() - 1 + 8
        check(h == 2**d)
        Y = bits[self.W[1 << np.arange(d)]]
        check(np.array_equal(index(bits[:h, :d] @ Y), self.W))
        self.windex = np.full(65536, -1, dtype=np.int32)
        self.windex[self.W] = np.arange(h)
        # A physical high u is represented by its products against Y.
        self.proj = (bits @ Y.T % 2) @ (1 << np.arange(d, dtype=np.int32))
        q, self.R = np.unique(self.proj, return_index=True)
        check(np.array_equal(q, np.arange(h)))
        self.h = h
        self.n = h * 65536

    def addr(self, x, physical):
        a, b = index(x), index(x >> 1)
        if physical:
            return a * self.h + self.proj[b]
        check(np.all(self.windex[a] >= 0))
        return self.windex[a] * 65536 + b

    def generator(self, M, physical):
        # Tables for a map on indices. Only used for decompressing the input.
        lo = bits if physical else bits[self.W]
        hi = bits[self.R] if physical else bits
        r = self.addr(lo @ M, physical)
        s = self.addr(2 * (hi @ M), physical)
        check(s.min() >= 0 and s.max() < len(hi))
        return r, s

    def short(self):
        D = integral(2 * B.inv())
        a = []
        for sq, v in grid.shells():
            if sq == 5:
                continue
            t = v @ D
            check(not (t % 4).any())
            a.append(self.addr(t // 4, True))
        q = np.unique(np.concatenate(a))
        check(len(q) == 4320 + 61440 and q.min() > 0)
        return q

    def read(self, name, physical, directory=here):
        # Representatives are expanded by closure under the listed maps.
        # The proof will check every array entry independently of any symmetry.
        head, data = (directory / (name + ".txt")).read_text().strip().split("\n\n")
        kind, *maps = head.splitlines()
        check(kind == ("primal" if physical else "dual"))
        gen = [self.generator(digits(m).reshape(16, 16), physical) for m in maps]
        size = self.h if physical else 65536
        a = np.zeros(self.n, dtype=np.int64)
        total = 0
        support = 0
        for line in data.splitlines():
            rep, v, m = line.split()
            v, m = int(v), int(m)
            check(m >= 1 and v != 0)
            total += m * abs(v)
            support += m
            check(total < 2**62)
            j = self.addr(digits(rep), physical)
            check(a[j] == 0)
            a[j] = v
            cur = np.array([j], dtype=np.int32)
            n = 1
            while len(cur):
                x, y = cur // size, cur % size
                chunks = []
                for r, s in gen:
                    w = r[x] ^ s[y]
                    chunks.append(w[a[w] == 0])
                cur = np.unique(np.concatenate(chunks))
                n += len(cur)
                a[cur] = v
            if n != m:
                raise ArithmeticError((name, rep, n, m))
        check(a[0] > 0 and np.count_nonzero(a) == support and int(np.abs(a).sum()) == total)
        print(name, "support", support, "absolute sum", total, flush=True)
        return a.reshape(-1, size)

    def transform(self, a, physical):
        # First, transform the high digits. Multiply by i to the product
        # of the low digits. Check that the imaginary part vanishes.
        t = np.empty(a.T.shape, dtype=np.int64)
        U, V = (bits, bits[self.W]) if physical else (bits[self.W], bits)
        for start in range(0, len(U), 64):
            block = a[start : start + 64]
            hadamard(block)
            phase = U[start : start + 64] @ V.T % 4
            check(not np.any(block[phase % 2 == 1]))
            t[:, start : start + 64] = (grid.real[phase] * block).T
        del a
        for start in range(0, len(t), 64):
            hadamard(t[start : start + 64])
        return t

    def verify(self, name, physical):
        a = self.read(name, physical)
        ix = self.short()
        b = int(a[0, 0])
        if physical:
            check(np.count_nonzero(a > 0) == 1 + np.count_nonzero(a.ravel()[ix] > 0))
        else:
            check(a.min() == 0)
        t = self.transform(a, physical)
        del a
        check(t.min() >= 0)
        r = Fraction(int(t[0, 0]), b)
        check(r == ratios.get(name[:2], 256))
        if name in POS:
            check(physical and r == 256)
            extra = np.flatnonzero(label[self.W])
            low = min(int(t[j].min()) for j in extra)
            check(322 * low >= b)
            print(name, "gap", Fraction(low, b))
        elif not physical:
            check(r < 256 and not np.any(t.ravel()[ix]))
        print(
            name,
            "tested",
            2 * self.n,
            "entries, zeros",
            self.n - np.count_nonzero(t),
            "ratio",
            r,
            flush=True,
        )


def hadamard(a):
    for i in range(a.shape[1].bit_length() - 1):
        p = a.reshape(-1, 2, 1 << i)
        u = p[:, 0].copy()
        p[:, 0] += p[:, 1]
        p[:, 1] = u - p[:, 1]


if __name__ == "__main__":
    reps, lower = classify()
    yes, no = closure(POS, lower, False), closure(NEG, lower, True)
    check(not (yes & no) and (yes | no) == set(reps))
    print("Sharp types", sorted(yes))
    print("Obstructed types", sorted(no))
    names = POS | NEG | {s + "-dual" for s in NEG}
    for name in sys.argv[1:] or sorted(names):
        check(name in names)
        Cell(reps[name[:2]]).verify(name, len(name) == 2)
        print("PASS", name, flush=True)
