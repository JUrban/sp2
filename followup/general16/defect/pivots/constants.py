"""Exact integer checks for the ordered inner product bound, d=16, L=4."""

d = 16
scale = 1000000
# q, first excluded m, K in millionths
rows = (
    (2, 65, 9500),
    (3, 53, 5000),
    (4, 49, 3500),
    (5, 46, 1200),
    (6, 45, 1450),
    (7, 44, 1090),
    (8, 43, 670),
    (9, 43, 810),
    (10, 42, 460),
    (11, 42, 520),
    (12, 41, 185),
    (13, 41, 280),
    (14, 41, 300),
    (15, 41, 300),
    (16, 41, 280),
)


def verify(q, m, k):
    if not q ** (m - 1 - 2 * d) <= 4**d < q ** (m - 2 * d):
        raise ValueError("first excluded length", q, m)
    left = (4 * scale + 4 * k) ** d
    right = scale**d * q ** (m - 2 * d)
    if left >= right:
        raise ValueError("unperturbed rank", q)
    for s in range(1, m - d + 1):
        a = left * (d + s) ** d * (q * q * (d + s) * k) ** s
        b = right * d**d * scale**s
        if a**2 >= b**2 * s**s:
            raise ValueError("augmented determinant", q, s)
    print(f"q={q:2d} m={m} K={k:4d}/1000000   PASS on 0 <= s <= {m - d}")


if __name__ == "__main__":
    for row in rows:
        verify(*row)
