"""An averaged chord inequality for all neighbors up to squared distance 4.04."""

from separate import cost, cover, zonal, R, pairwise, Path

d = [100000, 589606, 4066531, 20275164, 25168861, 114201198, 39040248, 222704587]
e = R(1, 25)
b = 4 / (4 + e)


def angle(s):
    err = e * e / (4 * s)
    return (2 + e - s / 4 + err) / (4 - s / 4 - err)


if __name__ == "__main__":
    assert __debug__ and cost(0, d) < 4262
    print("Zonal value at one", cost(0, d))
    z = [
        R(68072, 5267025),
        R(11948, 78489),
        R(3464216, 5886675),
        R(29368, 23409),
        R(19712, 14535),
        R(32, 57),
    ]
    for i in range(6):
        x = R(i, 6)
        assert zonal(x, 15, z) == (x - R(4, 15)) * (x * x + R(10, 9) * x + R(31, 153)) ** 2
    assert angle(R(16, 3)) < R(4, 15)
    assert 303 < sum(z) / z[0] < 304
    assert angle(R("7.9789")) < R(1, 40)
    assert 46 < 2 * (1 - R(1, 40)) / (R(1, 15) - R(1, 40)) < 47
    assert 8 / (R("8.38") - 8 - 4 * e) < 37
    assert 8 / (R("10.5605") - 8 - 4 * e) < 4
    s = [
        R(x)
        for x in ["4", "16/3", "6.001", "7.9789", "8.38", "10.3987", "10.5605", "13.1384", "16.16"]
    ]
    h = [0, R(3, 16), 0, 1, R(3, 2), 0, 13, 0]
    for (x, y), u, m in zip(pairwise(s), h, [0, 303, 0, 46, 36, 0, 3, 0]):
        n = cover(b * x, min(y, 16), u, d)
        assert m * u < 57
        print(x, y, "strict bound", u, "intervals", n)
    for line in Path(__file__).with_name("profile.txt").read_text().splitlines()[1:]:
        r = R(line.split()[0])
        if r <= 16 + 4 * e:
            cover(b * r, min(r, 16), 0, d)
    assert R(4320 * (4320 - 4262), 57) > 4395
    print("All profile chords have strictly negative perturbed Q.")
