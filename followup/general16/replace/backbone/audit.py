"""Second check of the integer certificates in half.pdf.

Ignore the supplied symmetry generators. Enumerate the affine group on four
binary coordinates, and all sign orbits under the full mask stabilizers.
Run with NumPy. No optimization or floating point operations.
"""

from itertools import product
import json
from pathlib import Path
import numpy as np


def require(cond):
    if not cond:
        raise ArithmeticError()


def bases():
    def extend(b):
        if len(b) == 16:
            yield b
            return
        for x in range(1, 16):
            if x not in b:
                yield from extend(b + [x ^ i for i in b])

    return np.array(list(extend([0])), dtype=np.int16)


def main():
    F = json.loads(Path(__file__).with_name("rows.json").read_text())
    X = np.arange(16, dtype=np.int16)
    aff = (bases()[:, None, :] ^ X[None, :, None]).reshape(-1, 16)
    require(aff.shape == (322560, 16))
    R = np.array(
        [
            [int(((a & x).bit_count() + b) & 1) for x in range(16)]
            for b in (0, 1)
            for a in range(16)
        ],
        dtype=np.int64,
    )
    unit = 2 ** np.arange(16, dtype=np.int64)
    code = R @ unit
    A = (np.arange(65536, dtype=np.int64)[:, None] >> X) & 1
    dual = np.flatnonzero(np.max((A @ R.T) & 1, axis=1) == 0)
    covered = set(code)
    print("affine group", len(aff), "affine words", len(code), "dual words", len(dual))
    for mask in [15, 831, 854]:
        m = A[mask]
        transformed = m[aff] @ unit
        G = aff[transformed == mask]
        covered.update(map(int, np.unique(transformed)))
        covered.update(map(int, np.unique(transformed ^ 65535)))
        complete = set()
        total = 0
        terms = [
            (s, i, j) for s in 1 - 2 * R for i in np.flatnonzero(m) for j in np.flatnonzero(1 - m)
        ]
        for word, d, coefs in F[str(mask)][1]:
            require(type(word) is int and 0 <= word < 65536 and type(d) is int and d > 0)
            lhs = [0] * 16
            cost = 0
            for index, a in coefs:
                require(type(index) is int and 0 <= index < len(terms) and type(a) is int and a > 0)
                c, i, j = terms[index]
                cost += a
                for l in range(16):
                    lhs[l] += a * int(c[l]) * (-3 if i == l or j == l else 1)
            require(lhs == [(-1) ** ((word >> l) & 1) * d for l in range(16)])
            require(cost <= 2 * d)
            imgs = np.unique(A[word][G] @ unit)
            orbit = set(map(int, (imgs[:, None] ^ code[None, :]).ravel()))
            if cost == 2 * d:
                require(orbit.issubset(set(code) | (set(code ^ mask) if mask == 15 else set())))
            complete.update(orbit)
            total += 1
        print("mask", mask, "stabilizer", len(G), "sums", total, "signs", len(complete))
        require(len(complete) == 65536)
    require(covered == set(dual))
    print("PASS")


if __name__ == "__main__":
    main()
