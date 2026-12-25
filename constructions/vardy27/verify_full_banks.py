"""Check a binary-code certificate and the low-radius bounds for full banks."""

from fractions import Fraction
from math import comb

from verify import stocks, verify_matching_construction


LENGTH = 28
COEFFICIENTS = {
    1: Fraction(4873, 7105),
    2: Fraction(432, 1225),
    3: Fraction(3481, 15225),
    4: Fraction(2, 21),
    5: Fraction(2321, 40600),
    6: Fraction(8, 525),
    7: Fraction(199, 24360),
    12: Fraction(1, 3675),
    13: Fraction(1, 852600),
}


def krawtchouk(degree, weight):
    return sum((-1)**i * comb(weight, i) * comb(LENGTH-weight, degree-i)
               for i in range(max(0, degree+weight-LENGTH), min(weight, degree)+1))


def polynomial(weight):
    return 1 + sum(y*krawtchouk(degree, weight) for degree, y in COEFFICIENTS.items())


if __name__ == "__main__":
    assert all(value > 0 for value in COEFFICIENTS.values())
    assert all(polynomial(weight) <= 0 for weight in range(8, LENGTH+1, 2))
    assert polynomial(0) == Fraction(5636096, 175) < 2**15
    for distance in range(1, 8):
        hamming_volume = sum(comb(LENGTH, i) for i in range((distance-1)//2+1))
        copies = 2 if distance <= 4 else 1
        assert copies * distance**14 < 2**LENGTH * hamming_volume
    print("Certified the high-radius binary bound and every low-radius inequality")
    first, second = stocks()
    assert min(word.bit_count() for word in first if word) == 8
    assert min(word.bit_count() for word in second if word) == 8
    verify_matching_construction(first, second, punctures=0, normal_dimension=0)
