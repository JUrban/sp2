"""Adversarial tests for the two polynomial signs and strict endpoints."""
from fractions import Fraction as Q
import unittest
from tempfile import TemporaryDirectory

from check import compile_verifier, decimal_bound, ray_pair, squared


class Tests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.temp = TemporaryDirectory()
        cls.exe = compile_verifier(cls.temp.name)

    @classmethod
    def tearDownClass(cls):
        cls.temp.cleanup()

    def test_threshold(self):
        # n=4 gives -P(s)=s/2-3, H(s)=s/2+1, up to scale.
        z = [2**193,2**192]
        delta = Q(1,3**40)
        ray_pair(self.exe,4,z,6+delta)
        for start in [Q(6),6-delta]:
            with self.assertRaises(AssertionError):
                ray_pair(self.exe,4,z,start)

    def test_physical(self):
        # -P(s)=(s-6)((s-8)^2+e). H has positive coefficients.
        for sign in [1,0,-1]:
            q = 2**80
            z = [262*q+5*sign,90*q+sign,26*q,6*q]
            if sign>0:
                ray_pair(self.exe,2,z,Q(7))
            else:
                with self.assertRaises(AssertionError):
                    ray_pair(self.exe,2,z,Q(7))

    def test_fourier(self):
        # H(s)=(s+2)((s-4)^2+e). -P is positive on [14,infinity).
        for sign in [1,0,-1]:
            q = 2**81
            z = [26*q+3*sign,-6*q+sign,6*q,6*q]
            if sign>0:
                ray_pair(self.exe,2,z,Q(14))
            else:
                with self.assertRaises(AssertionError):
                    ray_pair(self.exe,2,z,Q(14))

    def test_upper(self):
        self.assertEqual(squared(4,Q(8),9,3),(Q(9,4),Q(9,4)))
        # For n=3 and s0=8, the expression is 4/(3 sqrt(pi)).
        self.assertEqual(decimal_bound(3,Q(8),1,1,'0.76'),
                         '7.52252778063675049264105935414363448E-1')
        with self.assertRaises(AssertionError):
            decimal_bound(3,Q(8),1,1,'0.75')


if __name__=="__main__":
    unittest.main()
