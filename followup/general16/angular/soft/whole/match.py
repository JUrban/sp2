"""Compare every integer control value from the two expansions at common precisions."""

import numpy as np
import check, other

if __name__ == "__main__":
    assert __debug__
    for f, p, e in zip([other.diagonal, other.pairs], check.data(check.read()), [18, 24]):
        a = check.control(p, e)
        b = f(other.load())
        assert a.shape == b.shape and np.array_equal(a, b)
        print(f.__name__, a.size, "all rounded coefficients agree at scale", e)
