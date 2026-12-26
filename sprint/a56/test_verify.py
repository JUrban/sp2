"""Small regression tests for integer transforms and rigorous ray checks."""
import unittest
from flint import arb, arb_poly, ctx, fmpq as Q, fmpq_poly as Poly

if __package__:
    from .verify import polynomials, ray
else:
    from verify import polynomials, ray


class VerifierTests(unittest.TestCase):
    def setUp(self):
        self.prec = ctx.prec
        ctx.prec = 512
        self.x = arb_poly([0, 1])

    def tearDown(self):
        ctx.prec = self.prec

    def test_integer_transforms(self):
        x = Poly([0, 1])
        for n in (281, 800):
            z = [3-7*i for i in range(25)]
            p, h = polynomials(n, z)
            a = Q(n, 2)
            laguerre = [Poly([1]), 1-x/a]
            for i in range(1, len(z)-1):
                laguerre.append(((2*i+a-x)*laguerre[-1]-i*laguerre[-2])/(a+i))
            for sign, computed in ((1, p), (-1, h)):
                expected = sum((sign**j * v * laguerre[j] for j,v in enumerate(z)), Poly([]))
                for j, v in enumerate(expected.coeffs()):
                    self.assertLessEqual(computed[j].lower().fmpq(), v)
                    self.assertGreaterEqual(computed[j].upper().fmpq(), v)
                    self.assertLess(computed[j].rad(), arb(2)**-400)

    def test_narrow_minimum(self):
        for cuts in ([], [Q(1), Q(3)], [Q(1), Q(2), Q(3)]):
            base = (self.x-2)**2
            self.assertGreater(ray(base+arb(2)**-80, Q(0), cuts), 0)
            for p in (base, (self.x-arb(5)/3)**2-arb(2)**-58):
                with self.assertRaises(AssertionError):
                    ray(p, Q(0), cuts)

    def test_truncation(self):
        # The last coefficient is tiny, but the sign of the interior minimum
        # decides the proof. A uniform lower estimate on the tail must be safe.
        base = (self.x-2)**2 + (self.x*arb(0.25))**180
        cuts = [Q(3, 2), Q(5, 2), Q(3)]
        self.assertGreater(ray(base+arb(2)**-50, Q(1), cuts), 0)
        with self.assertRaises(AssertionError):
            ray(base-arb(2)**-50, Q(1), cuts)

    def test_endpoints_and_tail(self):
        x = self.x
        cuts = [Q(5), Q(9)]
        self.assertGreater(ray(x-2, Q(3), cuts), 0)
        for p in (x-3, 5-x, (x-100)*(x-101)):
            with self.assertRaises(AssertionError):
                ray(p, Q(3), cuts)


if __name__ == '__main__':
    unittest.main()
