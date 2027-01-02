"""Numerical cross-check of the two arc constructions. Requires mpmath."""

import mpmath as mp

mp.mp.dps = 65
pi_i = mp.j * mp.pi
T, U, I = mp.matrix([[1, 1], [0, 1]]), mp.matrix([[1, 0], [-2, 1]]), mp.eye(2)
assert (T * U) ** 2 == -I


def odd_terms(m, j, z):
    for A, sign in ((U * T * U, -1), (T * U, 1), (U, -1), (I, 1)):
        den = A[1, 0] * z + A[1, 1]
        yield (
            (A[0, 0] * z + A[0, 1]) / den,
            den ** (-8 - j) * mp.exp(-2 * m * pi_i * z) * sign / 2,
        )


def even_terms(m, j, z):
    q = mp.exp(pi_i * z)
    a, b, c = (mp.jtheta(k, 0, q) ** 4 for k in (2, 3, 4))
    l = 2 * m - 1 - j // 2
    yield z, 16 ** (2 * m) * ((b + c) / 2) ** l / (a ** (2 * m) * b * c)


# Composite quadrature, no straightening the transformed arc.
def test(m, j, nodes):
    P = [0] * 3
    F = [0] * 5
    k = 8 + j
    for z, b in nodes:
        for w, h in (odd_terms if j % 2 else even_terms)(m, j, z):
            c = b * h
            p = mp.exp(2 * pi_i * w)
            r = mp.exp(-pi_i / w)
            for i in range(len(P)):
                P[i] += c * p ** (i + m)
            for i in range(len(F)):
                F[i] += c * w ** (-k) * r ** (i + 2)
    P[0] -= 1
    return max(map(abs, P)), max(map(abs, F))


if __name__ == "__main__":
    x, b = mp.gauss_quadrature(36, "legendre")
    N = 12
    nodes = [
        ((2 * i + 1 + z) / (2 * N) + (-1 + mp.j) / 2, w / (2 * N))
        for z, w in zip(x, b)
        for i in range(N)
    ]
    for m, j in [(2, 0), (2, 6), (4, 14), (3, 1), (3, 7), (2, 13)]:
        e, d = test(m, j, nodes)
        print(
            "shell", m, "degree", j, "physical", mp.nstr(e, 3), "Fourier", mp.nstr(d, 3)
        )
        assert e < mp.mpf("1e-32") and d < mp.mpf("1e-32")
