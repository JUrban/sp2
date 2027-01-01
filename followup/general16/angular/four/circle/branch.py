"""Subspaces in which the dependence on the second endpoint is small."""

import numpy as np
from circle import tables
from scan import spectrum, import_file


def extract(t, top):
    r = np.sqrt((1 + t) * 0.5)
    s = np.sqrt((1 - t) * 0.5)
    # First frame is x and the transverse unit vector towards y.
    # Second frame is e=(x+y)/|x+y| and f=(x-y)/|x-y|.
    T = np.array([r, s, s, -r])
    X = np.column_stack(([1, 0, 0, 1.0 - 1.0e-6], T))
    for p, q, K in tables(X, top):
        h = p - q + 1
        b = h // 2 + int(h % 2 == 1 and q % 2 == 0)
        if b == 0:
            continue
        z, V = np.linalg.eigh((np.eye(h) - K[:, :, 0]) * 1.0e6)
        k = np.arange(q, p + 1)
        assert np.max(abs(z - k * (k + 13) / 14) / (z + 1)) < 0.001
        B = K[:, :b, 1:] + (-1) ** q * K[:, ::-1, 1:][:, :b]
        B *= np.sqrt(0.5)
        if 2 * b > h:
            B[:, -1] *= np.sqrt(0.5)
        D = np.einsum("ih,ikm->mkh", V.conj(), B)
        # Each column is real up to phase.
        E = D.transpose(2, 0, 1).reshape(h, -1)
        E *= np.exp(-1j * np.angle(E[np.arange(h), np.argmax(abs(E), axis=1)]))[:, None]
        assert np.max(abs(E.imag)) < 2.0e-8, np.max(abs(E.imag))
        yield p, q, E.real.reshape(h, len(t), b).transpose(1, 2, 0)


def reduced(t, top):
    for p, q, E in extract(np.array([1.0, -1.0]), top):
        allowed = np.max(abs(E), axis=1) > 0.00001
        cols = []
        for i in range(E.shape[2]):
            for j in range(2):
                if allowed[j, i]:
                    c = E[j, :, i]
                    if cols:
                        L = np.array(cols)
                        c = c - (L @ c) @ L
                    if np.linalg.norm(c) < 1.0e-6:
                        continue
                    cols.append(c / np.linalg.norm(c))
                    if len(cols) == E.shape[1]:
                        break
            if len(cols) == E.shape[1]:
                break
        assert len(cols) == E.shape[1]
        yield p, q, np.repeat(np.array(cols).T[None], len(t), axis=0)


def test(path, top):
    r, N, Q = import_file(path)
    import os

    fun = reduced if os.getenv("BISECT") else extract
    for (p, q, E), (a, b, V) in zip(fun(r.t, top), spectrum(r, N, Q, top)):
        assert (p, q) == (a, b)
        ls, U = np.linalg.eigh(V)
        if ls[0] > -1.0e-6:
            continue
        m, k, l = E.shape

        def numeric(j):
            W = np.linalg.qr(E[:, :, :j])[0]
            A = np.einsum("ixp,ixjy,jyq->ipjq", W, V.reshape(m, k, m, k), W, optimize=True)
            return np.linalg.eigvalsh(A.reshape(m * j, m * j))[0]

        u = U[:, 0].reshape(m, k)
        f = np.sum((np.einsum("ixp,ix->ip", E, u)) ** 2, axis=0)
        print(
            p + q,
            q,
            k,
            " | ",
            *[round(float(numeric(j)), 5) for j in [1, 2, 3, 4, 5, 7] if j < k],
            " | ",
            round(float(ls[0]), 5),
            " | ",
            np.round(f[:7], 3),
        )


if __name__ == "__main__":
    import sys

    test(sys.argv[1], int(sys.argv[2]))
