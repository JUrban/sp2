# Quadratic contact weights in sixteen dimensions

**[Nine-page proof](quad.pdf)** · [Source](quad.tex) · [Index formula](../README.md) · [Gaussian derivative giving the scalar kernel](../../../pole.pdf) · [Earlier Korn bound](../../../../../korn/README.md)

## Result

Attach an arbitrary vector to each point of a finite packing. The kernel $\mathcal K$ in the paper has positive semidefinite block matrix on this or **any** finite set. Its diagonal block is $270I$. At distance two it gives the negative orthogonal projection onto the contact direction. At greater distances its eigenvalues have the sign of $-\sin(\pi s/2)$ in squared distance $s$. They all vanish at every larger even square. These formulas give a directional contact inequality with signed terms beyond contact. It does not settle the kissing or packing problem.

With zero mean and double Fourier zeros at squared frequencies $2,3,\ldots$, together with those physical zeros, the kernel with the specified contacts is unique among even symmetric Schwartz kernels. A scalar contact value $-u^\top T u$ in unit direction $u$ works with the same requirements and positive definiteness exactly when
\[
             208T+41\,\operatorname{tr}(T)I\succeq 0.
\]
Let $A$ be the trace kernel. In the positive semidefinite order on full block matrices, $\mathcal K$ lies between $(41/864)AI$ and $(83/288)AI$. These are best possible over arbitrary finite lists. At an even-distance configuration with every star of size 4320 and isotropic, the two operators reduce to sums over contacts. For any finitely supported displacement field,
\[
   \frac{41}{216}\sum_{p,v}|\Delta w|^2
       \le \sum_{p,v}(v\cdot\Delta w)^2
       \le\frac{83}{72}\sum_{p,v}|\Delta w|^2.
\]
Here $|v|=2$ and $\Delta w=w(p+v)-w(p)$. All contacts are counted once in each orientation. The same holds per period for periodic sets and fields. Sharpness of these last constants on a particular set is a separate question.

## Review and arithmetic

Check the harmonic lift from the twenty-dimensional formula, especially the elliptic pole cancellation and the negative Fourier sign in degree two. Section 4 derives the two physical integrands and their sign inequalities. The proof on the Fourier side uses hyperbolic functions and a continued Laplace transform. For the last two signs the paper gives the full rational calculation with degree 17 truncations and analytic bounds on both tails. The ordinary Python script below suffices for that step. It takes no input files.

Run with assertions enabled in this directory.

~~~sh
set -eo pipefail
python -ISB low.py | diff -u low.log -
python -B cross.py | diff -u cross.log -
python -B hankel.py
~~~

* [Exact coefficient test](low.py) · [Log](low.log). Only the standard library. The displayed lower bounds use all coefficients through degree seventeen. A trial shorter test combined dropping positive terms with dropping positive polynomial coefficients, losing the desired bound.
* [Independent calculation](cross.py) · [Log](cross.log). Requires python-flint. Build the six power series by Jacobi products and the original seeds, compare with the direct theta expansions, and check the polynomial signs by a second method.
* [Hankel test](hankel.py) · [Log](hankel.log). Requires NumPy, SciPy, mpmath and the parent files in this archive. Invert the Fourier formulas numerically by Bessel integration in dimensions 16 and 20 and compare with the physical formulas at and between shells. This last test provides a diagnostic independent of the contour proof. It is not used to certify any sign.

## Working notes

[Plan](plan.md) · [Ratios](ratios.md) · [Trigonometric proof](physical.md) · [Hyperbolic proof](hyperbolic.md) · [Operator applications](operator.md). Use the paper for the final statements.
