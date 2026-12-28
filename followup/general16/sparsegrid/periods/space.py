"""Classify intermediate cells using only the five checked isometries."""

import importlib.util
from pathlib import Path
from math import prod

import numpy as np

source = Path(__file__).resolve().parents[1] / "four" / "check.py"
spec = importlib.util.spec_from_file_location("grid", source)
grid = importlib.util.module_from_spec(spec)
spec.loader.exec_module(grid)
check, integral, index, bits = grid.check, grid.integral, grid.index, grid.bits

B = grid.grid()
C = integral(B.inv().T * B.inv())
primal, dual = map(np.array, grid.automorphisms(B))

# Classes of L modulo 2G. Low-bit labels in L are the rows of bits.
labels, take, label = np.unique(index(bits @ C), return_index=True, return_inverse=True)
u = np.arange(256)
check(len(labels) == 256 and np.array_equal(labels[:, None] ^ labels, labels[u[:, None] ^ u]))
Z = bits[take]
actions = label[index(Z @ dual)]
check(all(np.array_equal(np.sort(a), u) for a in actions))
for a, d in zip(actions, dual):
    check(np.array_equal(label[index(bits @ d)], a[label]))
quadratic = ((Z @ C) * Z).sum(1) // 2 % 2


def basis(space):
    out = []
    s = {0}
    for x in space:
        if x not in s:
            s |= {x ^ y for y in s}
            out.append(x)
    check(s == set(space))
    return out


def extensions(V):
    s = set(V)
    for a in range(1, 256):
        if a in s:
            continue
        w = {a ^ x for x in V}
        s.update(w)
        yield tuple(sorted(list(V) + list(w)))


def subspaces(V):
    b = basis(V)
    names = [0]
    for v in b:
        names += [w ^ v for w in names]
    for a in range(1, len(V)):
        yield tuple(sorted(x for i, x in enumerate(names) if (a & i).bit_count() % 2 == 0))


def classify(verbose=False):
    """Use deterministic names in increasing order of the generating candidates."""
    act = actions.tolist()
    reps = {"0a": (0,)}
    lower = {"0a": set()}
    prev = {(0,): "0a"}
    candidates = [(0,)]
    for k in range(1, 9):
        choices = sorted({w for V in candidates for w in extensions(V)})
        seen = {}
        candidates = []
        for w in choices:
            if w in seen:
                continue
            candidates.append(w)
            name = str(k) + chr(96 + len(candidates))
            reps[name] = w
            lower[name] = {prev[V] for V in subspaces(w)}
            queue = [w]
            seen[w] = name
            for L in queue:
                for a in act:
                    v = tuple(sorted(a[x] for x in L))
                    if v not in seen:
                        seen[v] = name
                        queue.append(v)
            if verbose:
                print(
                    name, len(queue), int(quadratic[list(w)].sum()), basis(w), sorted(lower[name])
                )
        count = prod(256 - (1 << i) for i in range(k)) // prod(
            (1 << k) - (1 << i) for i in range(k)
        )
        check(len(seen) == count)
        prev = seen
    return reps, lower


def closure(keys, lower, forward):
    result = set(keys)
    for k in range(8):
        for v, above in lower.items():
            if forward:
                if above & result:
                    result.add(v)
            elif v in result:
                result |= above
    return result


if __name__ == "__main__":
    print("Type, orbit size, nonsingular count, basis, hyperplane types")
    reps, lower = classify(True)
    print("Total", len(reps), "including endpoints")
