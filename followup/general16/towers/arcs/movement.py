"""Test planar witnesses and corner deletions in the ideal rows."""

from collections import Counter
import runpy

examples = runpy.run_path("examples.py")
hbits = [1 << i for i in range(14)]
hmask = (1 << 14) - 1
tbits = [1 << 14, 1 << 15]


def witness(blocks):
    two = [b & hmask for b in blocks if (b >> 14) == 3]
    assert len(two) == 7
    hor = [b for b in blocks if not (b >> 14)]
    for bit in tbits:
        triples = [w & hmask for w in blocks if w & ~hmask == bit]
        assert len(triples) == 28
        for t in triples:
            assert sum((b & t).bit_count() == 1 for b in two) == 3
        # Both signed axes and all pure horizontal words have a triple
        # witness at each of the four unit planar displacements.
        for h in hbits:
            assert sum(bool(t & h) for t in triples) == 6
        for v in hor:
            assert sum((v & t).bit_count() == 2 for t in triples) >= 1


def corners(words):
    codes = {w & hmask: w >> 14 for w in words}
    assert len(codes) == 2048
    types = Counter()
    for x in range(1 << 14):
        seen = [(x ^ b, codes[x ^ b]) for b in hbits if x ^ b in codes]
        for j in hbits:
            if x & j:
                continue
            y = x ^ j
            end = sum(w in codes for w in (x, y))
            rec = dict(seen)
            rec.update((y ^ b, codes[y ^ b]) for b in hbits if y ^ b in codes)
            assert end <= 1
            if end:
                assert len(rec) == 2
                u, v = rec
                assert (u ^ v).bit_count() == 2 and rec[u] ^ rec[v] == 3
            else:
                assert set(rec.values()) == set(range(4)) and len(rec) == 4
                for u in rec:
                    for v in rec:
                        if u != v:
                            assert (u ^ v).bit_count() + (rec[u] ^ rec[v]).bit_count() == 4
            types[end] += 1
    assert types == {0: 86016, 1: 28672}
    print("square and diagonal-with-endpoint planes", types[0], types[1])


if __name__ == "__main__":
    assert __debug__
    w = examples["extended"](16)
    for words in [w, examples["switch"](w)]:
        systems = {frozenset(x ^ y for y in words if (x ^ y).bit_count() == 4) for x in words}
        for blocks in systems:
            witness(blocks)
        print("checked every witness in", len(systems), "systems")
        corners(words)
