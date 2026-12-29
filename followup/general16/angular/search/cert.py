from opt import *
from upper_bounds import __main__ as ku
from pathlib import Path
import math


def build(fit, exp=42):
    scale = 8192
    while max(fit.fees) * scale * 2**exp > 2**40:
        scale //= 2
    assert scale >= 512
    T = partial(eb.coefficients, jacobi=True)
    data = dict(
        n=16,
        N=fit.size,
        bits=232,
        b=[round(float(t) * scale * 2**232) for t in fit.b],
        Y=r9.dyadic_blocks(fit.F, scale, T),
        grid=exp,
        prices=[round(float(t) * scale * 2**exp) for t in fit.fees],
        local=[],
    )
    tilt = []
    for row, w in zip(fit.rules[436:], data["prices"][436:]):
        if not w:
            continue
        mesh, i, k, a, b = row
        vals = [int(mesh), int(i), int(64 * a), int(64 * b), w]
        assert k == 14 and vals[:4] == [mesh, i, 64 * a, 64 * b]
        tilt.append(vals)
    data["prices"] = data["prices"][:436]
    if tilt:
        data["tilt"] = tilt
    return data


def convert(src, dest=None):
    obj = read(src, brief=True)
    data = build(obj)
    if dest is not None:
        Path(dest).write_bytes(lzma.compress(json.dumps(data, separators=(",", ":")).encode()))
    return data


def write(data, path):
    volume, axis, bits, margin = ku.coupled(16, data["N"], data)
    assert len(data["prices"]) == 436 and min(data["prices"]) >= 0 and max(data["prices"]) <= 2**40
    extra = ku.neighbors.corrections(data, None)
    v, e, b = ku.bisector_grid(dict(data, prices=data["prices"][:227]), bits, volume, axis)
    with open(path, "w") as f:
        print(len(data["Y"]) - 1, file=f)
        for a in [v, e, b, extra]:
            print(*a, file=f)
        if "tilt" in data:
            print(len(data["tilt"]), file=f)
            for row in data["tilt"]:
                print(*row, file=f)
        print(0, file=f)


if __name__ == "__main__":
    st = time.time()
    data = convert(sys.argv[1], sys.argv[2] + ".xz")
    write(data, sys.argv[2])
    print(
        "created",
        sys.argv[2],
        len(data["prices"]),
        max(data["prices"]),
        time.time() - st,
        flush=True,
    )
