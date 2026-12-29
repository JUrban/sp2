# Parity and marked packings in dimension sixteen

[Eleven-page draft](color.pdf) · [TeX](color.tex) · [Initial plan](plan.md) · [Numerical check](check.py) · [Output](check.log)

**Every subset of any integral lattice in dimension 16 has number density at most $1/16$ if the chosen sites have separation at least two.** This includes arbitrary nonperiodic choices from lattices with shorter unoccupied steps. Here integral means that all inner products in the lattice are integers in the stated scale. This hypothesis is stronger than integer squared distances alone. The conclusion is sharp. No lattice optimality theorem or numerical certificate is used.

## Stronger statements

* [Theorem 1 and Corollary 2](color.pdf#page=1) allow any number of colors. Between distinct sites of one color require squared distances in $[4m,4m+2]$. Between colors require $[4m+1,4m+3]$, always with $m\ge1$. For the lattice case color by parity of the squared norm after translating into the lattice.
* [Theorem 8 and Corollary 9](color.pdf#page=7) require tests only on balls of some fixed finite radius. The colors, or even the ambient integral lattices, can be chosen independently in every ball. A sufficiently small fixed positive tolerance is allowed. Neither the radius nor the tolerance is explicit. There is a local stability term, and the periodic equality list from [the earlier paper](../../../solo16/modular.pdf) is unchanged.
* Theorem 8 also allows unit-vector marks in any dimension subject to a finite semidefinite test. [Section 8](color.pdf#page=10) gives a simpler graph test for the color version. For integer squared distances, connect pairs with squared distance divisible by four. Require that within each component no pair have squared distance congruent to three modulo four.
* [Proposition 10](color.pdf#page=11) is a signed inequality for arbitrary packings. A density excess forces an extensive positive sum even after optimizing the mark matrix. A single pair with squared distance in $(7,8)$ shows why the sum can be positive. The unrestricted density question remains open.

**[Extension to pieces and low counts](cross/README.md).** One can now use different colors on components at finite separation and delete sites with a small enough weighted degree, even locally.

## Review order

1. **Global upper bound.** Sections 1–5 give the full argument. The new modular kernel changes the sign in a cusp transformation. This shifts a sine to a cosine in space. On the frequency side the new function is positive away from the zero spheres and is dominated by the earlier one. Check both the factor three in the kernel and the continuation to squared frequencies below one. The difference vanishes at zero and is positive right above it.
2. **Equality.** Section 6 uses [the signed Fourier kernel](../../visible/visible.pdf) and the equality analysis in [the modular paper](../../../solo16/modular.pdf). The signed square root of the new spectrum has simple zeros. Consequently local division in frequency works even for a distributional spectrum.
3. **Localization.** Section 7 uses estimates (6.2)–(6.7) and the connected contact graphs in the modular paper. The main new issue is the error when the marks vary. Near a reference their squared differences are controlled by paths of contacts. The last step joins local matrices by a sum of squares. Choices in overlapping balls can be unrelated.

## Diagnostics

The proof is analytic. As a numerical check run the command below with NumPy, SciPy and mpmath in an ordinary Python environment. It imports the earlier [theta routines](../../../solo16/theta_check.py). On the test radii the maximum sampled discrepancy in the two directions of Fourier transformation was less than $2\cdot10^{-14}$.

~~~sh
python3 -B check.py
~~~

These are internal checks on a research draft. Independent review is welcome.
