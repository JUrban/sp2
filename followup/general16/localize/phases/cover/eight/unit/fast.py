from window import *
import ctypes

dll = ctypes.CDLL(str(w / "fast.so"))
dll.solve.argtypes = [ctypes.c_int, ctypes.c_void_p, ctypes.c_int64]
dll.solve.restype = ctypes.c_int64


def bound(T, limit=300000):
    m = np.ascontiguousarray(graph(T))
    return int(dll.solve(len(m), m.ctypes.data, limit))


def sample(t, n=500):
    odd = [x for x in range(256) if Q[x]]
    T = t
    for _ in range(n):
        for j in range(6):
            T = move(T, rng.choice(odd))
        S = [M[x] for x in T]
        for x in set(y & 240 for y in S):
            V = tuple(y ^ x for y in S)
            K = tuple((y >> 4) for y in V)
            if any(Q[T[i] ^ T[j]] for i, j in combinations(range(len(T)), 2) if K[i] == K[j] != 0):
                continue
            yield V


def screen(i, t, n=100):
    D = set()
    stats = Counter()
    for v in sample(t, n):
        if v in D:
            continue
        D.add(v)
        m = sum(x >= 16 for x in v)
        b = bound(v, 50000)
        if b > 0:
            print(i, v, b, len(D), flush=True)
            return
        stats[m, b < -50000] += 1
    print(i, "none", stats, flush=True)


if __name__ == "__main__":
    for i, l in enumerate(open("reps")):
        screen(i, list(map(int, l.split())), 25)
