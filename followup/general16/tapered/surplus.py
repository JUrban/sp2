"""Rational checks for the local improvement in the allocation theorem."""

from fractions import Fraction as Q
import json
from hashlib import sha256
from pathlib import Path
from math import factorial

here = Path(__file__).resolve().parent
raw = (here / "claim.json").read_bytes()
digest, upper, finite, volume = json.loads((here / "comparison.json").read_bytes())
assert __debug__ and sha256(raw).hexdigest() == digest
doc = json.loads(raw)
price = doc["taper_counts"]
cost = sum(x * y for x, y in zip(price, [7040, 7045, 7070], strict=True))
b = cost - 4320 * sum(price)
assert 0 < b < cost
N = 65535
for name, item in [("z", upper), ("finite", finite)]:
    z = json.loads((here / (name + ".json")).read_bytes())
    A = sum(z) * N + Q(doc["G"][0][0][0], 2) + cost
    assert 5 * cost < A
    ratio = Q(256, factorial(8)) * A / ((sum(z[::2]) - sum(z[1::2])) * N)
    assert 0 < ratio < Q(item)
    print(name, "A in original units", A / doc["unit"])
    print("Largest relative shortfall", cost / A)
    if name == "finite":
        v = Q(volume)
        assert v * (1 + cost / A) > Q("12.37266")
        assert v * (1 + b / A) > Q("11.25018")
        print("PASS  volume credited at zero > 12.37266 and at 4320 of each > 11.25018")
    else:
        assert ratio * (1 - cost / A) < Q("0.01844448")
        print("PASS  density at zero < 0.01844448")
