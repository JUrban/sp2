from meet import *
import numpy as np


def blocks(P, q, ends=(7, 13, 19)):
    s = np.array(P, float)
    K = np.zeros((len(ends), len(ends)))
    for i, b in enumerate(ends):
        L = max(0, (ends[i - 1] if i else 0) - q)
        for j, c in enumerate(ends):
            R = max(0, (ends[j - 1] if j else 0) - q)
            K[i, j] = min(1.0, np.linalg.norm(s[L : b - q, R : c - q], ord=2))
    return K


def estimate(K):
    v = np.array([0.93, 0.33, 0.047, 0.012])[: len(K) + 1]
    eps = v[-1]
    V = np.diag(np.sqrt(v[:-1] - eps))
    return 1 - 2 * eps - np.linalg.eigvalsh(V @ (np.eye(len(K)) + K) @ V)[-1]


if __name__ == "__main__":
    q = int(sys.argv[1])
    for p in map(int, sys.argv[2:]):
        P = envelope(q + 6, 18 - q, p - q)
        K = blocks(P, q)
        print(
            q,
            p,
            round(estimate(K), 6),
            round(estimate(K[:2, :2]), 6),
            K[np.tril_indices(3)].round(5),
            flush=True,
        )
