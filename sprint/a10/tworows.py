"""Two-edge version of the contact-pair rank check."""
from functools import cache
from itertools import combinations_with_replacement

import numpy as np

from leech import kernel, modular_matrix, mul


@cache
def cubic_indices(n):
    rows = {x: j for j, x in enumerate(combinations_with_replacement(range(n), 3))}
    return np.array([[rows[tuple(sorted((i, j, k)))]
                      for i, j in combinations_with_replacement(range(n), 2)]
                     for k in range(n)])


def cubic_product(B, n):
    ids = cubic_indices(n)
    out = np.zeros((ids.max()+1, n*B.shape[1]), dtype=np.int32)
    for k in range(n):
        out[ids[k], k::n] = B
    return out


def independent_products(A, B, n):
    """No cubic in both spans of products with linear forms."""
    if A.shape[1]+B.shape[1] > 4:
        return False
    rows = np.column_stack((cubic_product(A, n), cubic_product(B, n)))
    return modular_matrix(rows).rank() == rows.shape[1]


def two_edge_tree(p, candidates, equations, n):
    initial = equations(p)
    if any(a is None for a in initial):
        return None
    spaces = [tuple(map(kernel, initial))]
    count = 0
    for q in candidates:
        options = [equations(q), equations(q+p)]
        if any(a is None for opt in options for a in opt):
            continue
        count += 1
        children = []
        for parent in spaces:
            for rows in options:
                child = []
                for A, B in zip(rows, parent):
                    N = kernel(mul(A, B))
                    if not N.shape[1]:
                        break
                    child.append(mul(B, N))
                if len(child) == 2 and not independent_products(*child, n):
                    children.append(tuple(child))
        spaces = children
        if not spaces:
            break
        if count >= 8 or len(spaces) > 24:
            return None
    assert not spaces
    return count

