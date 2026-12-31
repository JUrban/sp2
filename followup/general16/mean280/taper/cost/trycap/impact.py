from opt import *
import sys

a = sys.argv[1]
obj, x, z = read(a)
w = z["y"] * z["wt"]
print("size", obj.size, w.sum(), z["y"].sum(), "prediction", float(z["t"]))


def evaluate(size):
    f = read(a, int(size), True)
    y = f.linear(x, full=True)
    mask = f.rules[:, 2] == 15
    avg = w @ y[0]
    print(
        size,
        "averaged bound",
        avg,
        "new prices",
        w @ (y[3][:, mask] @ f.fees[mask]),
        "active",
        (f.fees[mask] > 1e-10).sum(),
        "max",
        f.fees[mask].max(initial=0.0),
    )
    return avg


l = evaluate(obj.size)
t = evaluate(obj.size + 51)
print("zero predicted near", obj.size + l * 51 / (l - t))
