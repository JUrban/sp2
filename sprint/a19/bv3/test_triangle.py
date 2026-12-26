"""Independent exact checks of the triangle polynomial identities."""
import unittest
from flint import fmpq as Q, fmpq_poly as P
from triangle import certify,coefficients,transform,corrected_matrix


class TriangleTest(unittest.TestCase):
    def test_expansion(self):
        for d in (1,2,3,7):
            p=P([Q((-3)**i,i+2) for i in range(d+1)])
            for k in (0,1,7):
                A=coefficients(p,k)
                for u,v in [(Q(1),Q(1)),(Q(11,10),Q(6,5)),(Q(4,5),Q(7,6))]:
                    x=(u*u+v*v-1)/(2*u*v)
                    y=(1+v*v-u*u)/(2*v)
                    z=(1+u*u-v*v)/(2*u)
                    want=(2*u*v)**d*p.denom()*(p(x)+u**(2*k)*p(y)+v**(2*k)*p(z))
                    got=sum(A[i,j]*u**i*v**j for i in range(A.nrows()) for j in range(A.ncols()))
                    self.assertEqual(got,want)

    def test_correction(self):
        p=P([1,2,Q(1,3),-5]); f=P([Q(5,3),-2,9])
        U,V=Q(11,10),Q(7,6)
        k=3; d=3
        F=corrected_matrix(p,f,k)
        def term(a,b,d):
            x=(a*a+b*b-d*d)/(2*a*b)
            return d**(2*k)*(p(x)-(1-(a**(-2*k)+b**(-2*k))/2)*f(x))
        want=2*p.denom()*f.denom()*(2*U*V)**d*(U*V)**(2*k)*(term(U,V,Q(1))+term(Q(1),V,U)+term(Q(1),U,V))
        assert want==sum(F[i,j]*U**i*V**j for i in range(F.nrows()) for j in range(F.ncols()))

    def test_transform(self):
        for n in (1,3,12):
            Z=transform(n)
            for x in (Q(0),Q(1,7),Q(2)):
                for j in range(n+1):
                    self.assertEqual(sum(Z[i,j]*x**i for i in range(n+1)),x**j*(1+x)**(n-j))

    def test_signs(self):
        p=P([Q(-501,1000),1])
        for k in (0,1,4):
            self.assertGreater(certify(p,k,Q(11,10)),0)
            with self.assertRaises(AssertionError):
                certify(p+Q(2,1000),k,Q(11,10))


if __name__=='__main__':
    unittest.main()
