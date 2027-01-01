from family import *
from window import M


def key(t):
    dep, c = colored(t)
    return tuple(
        sorted(
            (c[i], tuple(sorted(c[j] for j, u in enumerate(t) if Q[x ^ u])))
            for i, x in enumerate(t)
        )
    )


def classes(f="left"):
    look = defaultdict(list)
    size = Counter()
    for line in open(w / f):
        r, p, l, *t = map(int, line.split())
        try:
            S = embed(r, p, l)
        except ValueError:
            continue
        T = tuple(S[x] for x in t)
        k = key(T)
        i = next((x for x in look[k] if match(x, T)), None)
        if i is None:
            i = T
            look[k].append(T)
        size[i] += 1
    print(
        "classes",
        len(size),
        "total",
        sum(size.values()),
        "hist",
        Counter(size.values()),
        flush=True,
    )
    with open(w / (f + ".sets"), "w") as F:
        for i, k in size.items():
            print(*[M[x] for x in i], file=F)


if __name__ == "__main__":
    classes()
