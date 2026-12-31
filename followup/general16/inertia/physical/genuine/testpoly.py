"""A Gaussian times a degree 167 polynomial of squared frequency."""

from config_new import here
import json
from common import ball, Poly


def polynomial():
    data = json.loads((here / "polynomial.json").read_text())
    a, w, c, d = [list(map(ball, data[k])) for k in ("nodes", "weights", "values", "slopes")]
    assert len(a) == len(w) == len(c) == len(d) == 84
    t = Poly([0, 1])
    out = Poly([])
    for i, x in enumerate(a):
        u = Poly([1])
        for j, y in enumerate(a):
            if i != j:
                u *= t - y
        out += u**2 * (c[i] + d[i] * (t - x)) * w[i]
    assert out.degree() == 167
    return out


def norm(f):
    return sum(map(abs, f.coeffs()))
