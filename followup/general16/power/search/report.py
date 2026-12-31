from sweep import *


def report(name):
    d = np.load(name)
    f = read(name, float(d["size"]))
    X = d["x"]
    y = d["w"] * d["unit"]
    y = y / y.sum()
    print(name, d["t"], len(X), np.max(y))
    Z = f.values(X)[0]
    f.N += 100
    F = f.values(X)[0]
    print(
        "low",
        y @ Z,
        "size",
        d["size"] + 100 * (y @ Z) / (y @ (Z - F)),
        "b",
        f.b.sum(),
        "fee",
        f.fees.sum(),
        "δ",
        ((y @ (Z - F)) * 1.0e6),
    )
    xx = X[:, 3:]
    for v in np.unique(xx):
        if v > 0 and (y @ np.mean(xx == v, axis=1)) < 0.001:
            continue
        print(v, round(float(y @ np.mean(xx == v, axis=1)), 4), end=" ")
    print()
    print(np.round(np.c_[X, y][np.argsort(-y)[:5]], 5))


for name in sys.argv[1:]:
    report(name)
