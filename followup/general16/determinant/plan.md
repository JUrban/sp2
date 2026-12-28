# Can integrality be imposed on a test instead of the packing?

December 28, 2026, 23:15 UTC.

For real packings the distance matrices need not have any special arithmetic. But a rounded matrix on the packing is integral by choice. A symmetric integer matrix $A$ satisfies $\sum_{\lambda\ne0}\log|\lambda|\ge0$, with multiplicity. Estimate the rounding error needed to make this true.

1. For a finite set on a sphere, a matrix of small-degree polynomials in the scalar products has bounded rank. Add a scalar matrix to center the diagonal on the chosen rounding, then use a comparison of the two eigenvalue lists. A large multiplicity near a noninteger eigenvalue induces a cost. Test near-common contacts using the three principal shells in the numerical fit of the unrestricted bound.
2. On any large torus try a kernel $f$ given by its Fourier integral. The cost of the high eigenvalues of its matrix on the packing should be bounded in terms of the Fourier amplitudes, since each frequency gives a single rank-one matrix with known trace. The distance from $f$ to the nearest integer occurs on the physical side. A positive test of this form is a possible way to include the nonlinearity of actual configurations in Fourier bounds.

Test both against concrete data. Look for an obstruction to near equality before investing in certification. The aim is still the general upper bound. The previous modular determinant test addresses only one particular distribution.
