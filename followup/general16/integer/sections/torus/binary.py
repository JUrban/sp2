from far import *
from itertools import combinations


def groups(g):
    bits = np.arange(256)[:, None] >> np.arange(8) & 1
    pts = bits @ g % 2 @ (1 << np.arange(8))
    actions = []
    for j in range(8):
        y = bits.copy()
        y[:, j] ^= (bits @ g[:, j]) % 2
        actions.append(y @ g % 2 @ (1 << np.arange(8)))
    # pts is a permutation converting simple coordinates to functional bits
    acts = np.array(actions)[:, np.argsort(pts)]
    labels = np.array([i for i in range(1, 256)])
    seen = set()
    for i, j in combinations(labels, 2):
        s = tuple(sorted((i, j, i ^ j)))
        if s in seen:
            continue
        queue = [s]
        seen.add(s)
        for t in queue:
            for a in acts:
                u = tuple(sorted(a[list(t)]))
                if u not in seen:
                    queue.append(u)
                    seen.add(u)
        yield s, len(queue), bits[list(s[:2])]


def graph2(V, f):
    bits = np.arange(256)[:, None] >> np.arange(8) & 1
    fn = bits @ f.T % 2 @ np.array([256, 512])
    val = np.full(1024, 4, dtype=np.int8)
    for i in reversed(range(len(V))):
        x = V[i]
        val[((x % 2) @ (1 << np.arange(8))) + ((x // 2 @ f.T) % 2 @ np.array([256, 512]))] = i

    def rows(ids):
        j = np.arange(1024)
        ii = ids[:, None]
        return val[ii ^ j ^ fn[(ii & ~j) % 256]]

    return val, rows


if __name__ == "__main__":
    g, V = shells(3)
    for s, k, f in groups(g):
        val, rows = graph2(V, f)
        near = np.where(val >= 3)[0]
        A = rows(near)[:, near] >= 3
        t = clique(A, 4)
        print(s, k, np.bincount(val), "excess", near[t].tolist() if t else None, flush=True)
