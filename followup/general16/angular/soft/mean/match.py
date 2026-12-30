"""Compare every initial control ordinate including extended degrees."""

import runpy
import numpy as np

if __name__ == "__main__":
    assert __debug__
    T = runpy.run_path("test.py")
    D, F, L, H = T["data"](*T["read"]())

    def elevate(P):
        return T["control"](P, pad=(19,) * 3)

    given = T["control"](D), T["control"](F), elevate(L), elevate(H)
    cond = runpy.run_path("second.py")["ordinates"](29)
    for A, B in zip(given, cond):
        assert np.array_equal(A, B)
        print(A.shape, len(A.flat), "identical rounded coefficients")
    print("total", sum(A.size for A in given))
