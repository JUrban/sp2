def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def single():
    # Simple roots. Center 0 has arms of lengths 1, 2, 4.
    edges = [(0, 1), (0, 2), (2, 3), (0, 4), (4, 5), (5, 6), (6, 7)]
    nbr = [[] for i in range(8)]
    for i, j in edges:
        nbr[i].append(j)
        nbr[j].append(i)

    def row(x):
        return [2 * x[i] - sum(x[j] for j in js) for i, js in enumerate(nbr)]

    seen = set()
    orbits = []
    for z in range(4**8):
        x = tuple((z >> (2 * j)) % 4 for j in range(8))
        if x in seen:
            continue
        queue = [x]
        seen.add(x)
        for y in queue:
            for i, a in enumerate(row(y)):
                v = y[:i] + ((y[i] - a) % 4,) + y[i + 1 :]
                if v not in seen:
                    queue.append(v)
                    seen.add(v)
        orbits.append(queue)
    assert len(orbits) == 10
    q = []
    matrix = []
    for C in orbits:
        x = C[0]
        b = row(x)
        q.append(dot(b, x) // 2)
        matrix.append([sum((1, 0, -1, 0)[dot(b, y) % 4] for y in D) for D in orbits])
    assert [sum(len(o) for o, a in zip(orbits, q) if a == i) for i in range(4)] == [
        1,
        240,
        2160,
        6720,
    ]
    return matrix, q
