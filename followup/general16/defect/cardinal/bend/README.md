# Positive energy near Barnes–Wall

[Nine-page proof](bend.pdf) · [LaTeX](bend.tex) · [Plan](plan.md) · [Radial check](check.py) · [Run](check.log) · [Refined run](strict.log)

For the [signed partition](../cardinal.pdf), define the energy difference
$$
 Q(\mu)=\iint C(z-w)d\mu(z)d\mu(w)-\sum_{x\in L}|(C*\mu)(x)|^2
$$
using the minimum-two Barnes–Wall lattice $L$ and a real finitely supported signed measure $\mu$. It is unchanged by adding arbitrary masses on $L$. Nonnegativity on the counting measure of every finite packing would imply the general theorem by Cauchy–Schwarz. The kernel changes sign in **both** variables, so this is a substantial condition.

* Theorem 1 proves nonnegativity with a quantitative gain for arbitrary real coefficients at the sites of an isometric image of $L$, provided **only the sites with nonzero coefficients** move by a sufficiently small amount. In particular every sufficiently small translation gives a contraction on square sums. The tolerance is existential.
* Theorem 2 allows movements independent from site to site for counting measures with small movements. For arbitrary finite changes of the full lattice with small changes to its contact vectors there is an estimate on the total signed potential at the moved points. It pays for its squared variation and for the squared relative movements. No bound on absolute movements is needed in this last estimate.
* Proposition 3 proves the second-order inequality on **all** finitely supported vector fields. The contact estimate in Lemma 4 pays for exactly the derivative correction. The long-distance shell estimate needs a strict margin. The nonlinear step on pages 8 and 9 uses the cancellation obtained by replacing a linear interpolation of two rotations by a rotation to second order.

These estimates concern points already labeled by the lattice. Establishing the sign on arbitrary packings and even contracting between two copies with unrestricted relative orientation are open. Positivity on every signed measure is false.

## Checking the calculations

Use Python with python-flint. Run the following in this directory.

~~~sh
python -B check.py
python -B check.py --strict
~~~

Both directed enclosures evaluate the same monotone integral with different subdivisions, precision and order of the theta sums. The upper sums through squared length 98 are below 0.000130872 and 0.000130548. Page 6 controls all larger lengths without computation. For review, check the sign and factor of four in the squared-radius derivatives on page 5, the averaging over paths with different numbers of steps on page 4 and the use of zero row sums over displaced copies on page 9.
