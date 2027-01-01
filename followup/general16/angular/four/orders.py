"""No numerical imports. Also verify the actual failure at the next degree."""

import integral
from paired import check

if __name__ == "__main__":
    integral.verify("s6100.json", marks=1)
    for p in ("s6100.json", "w5700.json"):
        check(p, 9, True)
