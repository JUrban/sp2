# Can a rigid contact configuration have a continuous tail?

[Nine-page proof](rigid.pdf) · [LaTeX](rigid.tex) · [Motivation](plan.md) · [Three-point obstruction](../../uniqueness/cyclic/README.md)

**Rigidity in every dimension.** On a spherical 4-design in dimension $d$, keeping all inner products above $-\alpha$ fixed to first order allows only infinitesimal rotations if $\alpha>1/(d+2)$. Theorem 1 gives the error in this statement in terms of just four harmonic moments. The coefficient is best possible for the signed quadratic form in the proof. The actual rigidity threshold could be better. Proposition 3 gives an explicit local inverse estimate in dimension 16.

**Application.** The proposed three-point data cannot come from a probability distribution of contact configurations. Even the part concerning two neighbors at distance two from a common center is impossible. The four projected tensor norms and the variation in contact number are small on average. This forces a positive fraction of the contact configurations to be rigid using just distances below 3.2. The short distances belong to a fixed set of seven, so up to rotation only finitely many of the qualifying configurations are possible. An angular polynomial then forces over 112500 ordered pairs on average at a finite list of longer distances, where the proposed law has no atoms at all.

Section 6 gives a continuous test using just pair and triple counts, valid for every center. Thus the proposed measures are also excluded as limits. The proof of positivity of this test uses actual configurations. The tolerance supplied by the finite covering estimate is too small for practical use. The argument leaves open both the existence of an extension to four-point positive measures and the general optimality question.

## Verification

Run the following with assertions enabled in this directory.

~~~sh
python3 -IS check.py
python3 -B cross.py
~~~

* [check.py](check.py) uses only standard Python. It evaluates the polynomial in Bernstein form on subintervals, integrates powers exactly up to an arctangent, bounds all radicals and checks the numerical implications of the inequalities. [Output](check.log)
* [cross.py](cross.py) is an alternative verification of the angular polynomial signs and four moment estimates using python-flint. It uses the Gegenbauer recurrence, an angular antiderivative and interval subdivision. It reads the seven radii and other parameters directly from the three-point witness. [Output](cross.log)

The proof of nonrealizability needs no earlier numerical certificate. It can be read using only this paper and the rational calculation. The mathematical arguments still need independent review.
