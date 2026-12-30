# Interpolating a Gaussian on Barnes–Wall

**[Eight-page proof](pole.pdf)** · [Source](pole.tex) · [Plan](plan.md) · [Pole and sign](pole.md) · [Spectral order](order.md)


**[Radial Schwartz interpolation](full/README.md)** · **[Index theorem and angular rigidity](full/even/README.md)**
## Main results

1. **A continuously varying modular pair.** In dimension sixteen with minimum separation two, take any $t>0$. There is an explicit radial Schwartz function $F_t$ equal to the Gaussian $t^{-8}\exp(-\pi |x|^2/t)$ at squared radii $2,4,6,\ldots$. Its error has the sign of $-\sin(\pi |x|^2/2)$ off the origin. Its Fourier transform is positive except at squared frequencies $2,3,4,\ldots$, where it has double zeros. Equivalently the signed correction has simple physical zeros and interpolates both values and first derivatives of a negative Gaussian on the reciprocal shells.
2. **An explicit price on arbitrary packings.** With normalized Gaussian sums at occupied sites, add the signed correction on distinct pairs. The result bounds the density excess by Corollary 2. Positive terms occur at squared distances in $(6,8),(10,12),\ldots$. The required correction decays at order $t e^{-2\pi t}$ as $t$ tends to infinity. The two limits of the family recover the [original modular function](../../../solo16/modular.pdf) and the [reciprocal sign](../../visible/visible.pdf). The [earlier Gaussian test](../cardinal/mean/spokes/gauss/README.md) instead has a finite list of intervals and a fixed positive tolerance, with an unspecified price constant.
3. **A spectral ordering.** Normalize each function by its mass. The Fourier transforms decrease together as $t$ grows. In a parameter built from the modular lambda function the signs of the derivatives alternate at every order (Theorem 4). This gives inequalities in positive semidefinite order on *arbitrary* sets, including arbitrary marks.
4. **Counting contacts.** Corollary 5 extracts a positive definite function $A$ of mass zero. At squared radii $0,2,4$ its values are $4320,120,-1$, and at all larger even squared radii its value is zero. Its sign alternates from one shell to the next. On any finite packing the sum of $-A$ over distinct ordered pairs is at most 4320 times the number of sites, with equality per period on Barnes–Wall. This counts contacts at weight one and has both positive and negative terms farther out. It gives no unconditional 4320 kissing bound.

The missing step is an upper estimate on the total Gaussian and pair scores. Despite the additional identities, the claim about general sphere packing remains open.

## Review and diagnostics

The proof is analytic. It includes the contour calculation for this pair and uses the classical theta identities cited in the paper. In Section 6, check which contour crosses the pole, the sign of the residue and convergence of the geometric expansion on the two different paths. In Section 8, check especially the continued transform between squared frequencies zero and one.

Use Python with NumPy, SciPy and mpmath. Compare with the included logs, allowing differences from floating point.

~~~sh
python -B sample.py
python -B contact.py
~~~

* [Gaussian interpolation check](sample.py) · [Log](sample.log). The two radial formulas are compared by direct integration of the Hankel transform in both directions. The largest observed absolute discrepancy was below $8\cdot10^{-13}$. The theta sum is also compared with the code construction. A quadrature node hit a removable singularity in an initial run. The code now evaluates the positive integral at that point.
* [Derivative check](contact.py) · [Log](contact.log). A new inverse transform recovers the first three prescribed values and tests the alternating signs. The finite differences are most accurate near $t=0.28$. At smaller $t$ the conversion to double precision before subtraction is problematic. An initial direct evaluation of the derivative seed at 120 decimal digits failed near the low endpoint because of cancellation. The current diagnostic uses 295 digits for that step.

These are checks of formulas, separate from the proof. Independent review is welcome.
