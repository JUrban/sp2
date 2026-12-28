# Lattices without short triangles

**[Counting short lines](counting/README.md)**. The sharp bound holds above quarter occupancy when the short labels span at most nine dimensions in the full parity quotient. In this range the case with an odd relation has volume per site above 16.08. The new paper also gives geometric bounds without prescribed periods.

[Six-page proof](sumfree.pdf) · [LaTeX](sumfree.tex) · [Exact verifier](check.py) · [Integers](cover.json) · [Numerical search](search/README.md)

**Theorem.** A full Euclidean lattice of dimension sixteen in which no three distinct points have all mutual distances below two has covolume greater than **4.2811995996**. Include collinear triples. The proof does not depend on the result on lattice optimality or any restriction on the metric.

**Binary packings.** For any binary labeling, if the occupied fraction of the labels is strictly above one quarter, a short triangle would forbid all three nonzero differences of a plane. Thus the theorem applies. For fractions in $(1/4,4.2811995996/16]$ the volume per site is strictly above sixteen in every rank. For example, at 17 occupied labels out of 64 it exceeds 16.117. This conclusion requires no particular shape of the code. The endpoints matter.

**Other subsets.** In an ambient lattice satisfying the short triangle hypothesis, any separated subset occupying at most $107/400$ of the sites has upper packing density strictly below Barnes–Wall. This includes nonperiodic subsets. The hypothesis on the ambient lattice remains essential in the argument. A related test for six independent translates is on page two and uses the actual short triangles. It leaves the general six-site question open.

## Verification

Run the following with assertions enabled in this directory. The first two use NumPy and python-flint. They rely on [core.py](../core.py), [verify.py](../verify.py) and [count.py](../count.py) in the parent directory.

~~~sh
python -B check.py cover.json
python -B check.py cover.json --fine --full
python -ISB account.py
~~~

[base.py](base.py) verifies positivity and the univariate bounds and generates polynomial upper estimates for the radial terms. [forms.py](forms.py) clears the positive denominators and constructs multivariate polynomials. [check.py](check.py) tests their signs in tensor Bernstein form on boxes intersected with half-spaces. The first [log](cover.log) records 5,172 final boxes. The second [log](fine.log) has 9,295 after starting over from a finer mesh and checking all orderings. [account.py](account.py) is an extra check on the pair counting in Section 2, using ordinary Python on [explicit small examples](account.log). It exercises every type of pair, including repeated outputs and ties. The proof does not require these examples.

[Search instructions](search/README.md) include a frozen set of sampling locations. In a separate directory the search reproduced the same integer arrays from those locations. The proof needs no optimizer. Independent review of the analytic steps, in particular Proposition 4, would be valuable.
