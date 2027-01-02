# Packing as a nonlinear integral inequality

**Update.** The [signed test without separation fails](../free/scans/README.md). The hard packing test below and the sampling criterion on separated sets remain open.

[Eight-page draft](level.pdf) · [LaTeX](level.tex) · [Plan and derivation](plan.md) · [Global energy estimates](../README.md)

Let $f$ be any smooth nonnegative function of compact support. Write $W(x)$ for the integral of $f$ over the open radius-two ball about $x$. **Ordinary Barnes–Wall optimality in dimension sixteen is equivalent to**
$$
    \int \frac{W(x)-16 f(x)}{1+W(x)} \,dx \ge 0 \quad\text{for all such }f.
$$
One can replace the denominator by $\max(1,W)$. The proof gives the exact density as a supremum in any dimension. The sign in dimension sixteen remains open.

* Pages 1–3 give the replacement and thinning arguments. A violation produces a finite group of sites that, suitably translated, can replace a smaller group in Barnes–Wall. The proof uses random priorities, with an additional probability of retention to control the volume of the entire union of neighborhoods. [Leinster and Meckes, Proposition 2](https://doi.org/10.3390/e18030088), relates finite graph diversity and independence.
* Page 4 gives a second equivalent condition. Cut $W$ off from above to leave integral $16\int f$. The square integral of the result must be at most $16\int fW$.
* Pages 5–7 give the corresponding equivalence for the **stronger** free energy conjecture. The signed modular kernel replaces the ball. Negative values are left unchanged. This inequality is equivalent to allowing all finite changes of the masses anywhere on or off one Barnes–Wall lattice with no separation hypothesis. The chemical potential must be fixed when averaging over translations. Only then optimize it.
* Page 8 places a nonlinear sampling inequality between the signed energy target and the ordinary packing problem.

All proofs here are analytic. The two equivalences do not establish the missing signs. The small amount of finite graph theory by itself supplies no proof of the required volume inequality.
