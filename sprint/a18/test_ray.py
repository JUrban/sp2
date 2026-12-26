"""Small exact regression examples for the ray proof."""

import unittest
from flint import ctx, fmpq as Q, fmpq_poly as Poly

if __package__:
    from .check import ray
else:
    from check import ray


class RayTest(unittest.TestCase):
    def setUp(self):
        self.prec = ctx.prec
        ctx.prec = 512
        self.x = Poly([0, 1])

    def tearDown(self):
        ctx.prec = self.prec

    def test_strict_minimum(self):
        p = (self.x-2)**2 + Q(1, 2**80)
        for cuts in [[], [1, 3], [1, 2, 3]]:
            self.assertGreater(ray(p, Q(0), 49, cuts), 0)

    def test_double_root(self):
        p = (self.x-2)**2
        for cuts in [[], [1, 3], [1, 2, 3]]:
            with self.assertRaises(AssertionError):
                ray(p, Q(0), 49, cuts)

    def test_tiny_negative_interval(self):
        # The negative minimum lies strictly between positive endpoints.
        p = (self.x-Q(5, 3))**2 - Q(1, 2**58)
        with self.assertRaises(AssertionError):
            ray(p, Q(0), 49, [1, 2])

    def test_tail_and_left_boundary(self):
        x = self.x
        self.assertGreater(ray(x-2, Q(3), 49, [5, 9]), 0)
        for p in (x-3, 5-x, (x-100)*(x-101)):
            with self.assertRaises(AssertionError):
                ray(p, Q(3), 49, [5, 9])


if __name__ == '__main__':
    unittest.main()
