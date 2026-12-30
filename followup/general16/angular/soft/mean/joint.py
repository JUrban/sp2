"""Recheck the changed diagonal for the stronger wide edge inequality."""

from runpy import run_path
import numpy as np

assert __debug__
T, S = map(run_path, ["test.py", "second.py"])
for U, lam, cap in [(8031, 8269, 573)]:
    A = T["control"](T["data"](*T["read"](), U, lam, cap)[0])
    B = S["diagonal"](*S["read"](), 29, U, lam, cap)
    assert np.array_equal(A, B)
    print(
        "U",
        U,
        "lambda",
        lam,
        "cap",
        cap,
        "match",
        A.size,
        "initial max",
        A.max(),
        "cover",
        T["cover"](A),
    )
