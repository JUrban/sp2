# Arbitrary weights and independent movements

[Seventeen-page research draft](phase.pdf) · [LaTeX](phase.tex) · [Initial plan and progress notes](plan.md) · [Earlier estimates](../bend/README.md)

Keep the sampling lattice $L$ equal to Barnes–Wall of minimum two. For a finite signed measure define
$$
   Q(\mu)=\iint C(z-w)\,d\mu(z)d\mu(w)
                     -\sum_{x\in L}|(C*\mu)(x)|^2
$$
with the [signed interpolation function](../cardinal.pdf). Its sign on the counting measures of all finite packings would suffice for the general sphere packing conjecture in dimension sixteen. Requiring the sign on **all real weights** at those centers is stronger.

**Theorem 1** proves the stronger sign for every finite packing near any **one** of the 256 translates of $L$ in its reciprocal lattice. Each selected site may move independently, subject to the separation constraint and a uniform small error. The tolerance is existential. The three estimates on page 2 quantify the result and give strictness away from the sampling lattice. Previous results on small movements required unit weights or a single isometry. Arbitrary relative positions and packings without the labels are open.

**Theorem 4** gives a separate test for any real translation. Two weak inequalities are necessary. Their strict versions are sufficient, with independent small movements. One concerns every Fourier character on the lattice. The other requires a symmetric matrix to be a nonnegative combination of the outer products of contact vectors. Its necessity comes from tapering the weights on a large ball and applying a small affine strain there.

## Points for review

* Pages 3–5 give the perturbation lemma. The derivative with respect to the second vector argument of a kernel gives the precise matrix that has to be in the contact cone. A weighted Korn estimate controls squared movements by the positive openings and the differences of the weights. For the residual after subtracting the first moment, summation by parts uses **two** differences.
* Pages 7–9 prove the strict translation tests for the 120 deep classes. The 512 nearest terms give enough to pay for every negative term on all other shells, by odd paths in that **same** class. This estimate uses transitivity and both signs of a character.
* Pages 10 and 11 treat the unshifted lattice. The cubic coefficient in the kernel of differences has the right sign. Interior of the cone follows from the design of the contact shell. The second variation with its gradient correction is [Proposition 3 of the earlier proof](../bend/bend.pdf).
* The 135 shallow classes have 31 extra characters with equality, so the strict tests of Theorem 4 cannot apply there. The exact cancellation on page 12 uses the spectral zeros on one half of a dual lattice. Page 14 compares weights that could have very different magnitudes or signs in different classes. This uses actual separation, including both neighbors in opposite contact directions.
* The estimates involve no density optimality assumption for lattices. The construction of $C$, the earlier second variation, and the coordinate and symmetry facts in the references remain dependencies.

## Rerunning the bounds

Use Python with python-flint. From this directory run

~~~sh
python -B bounds.py
python -B bounds.py --independent
~~~

[Code](bounds.py) · [First log](bounds.log) · [Other coordinates](other.log). The two computations use the two coordinate models in the paper with separate theta counts, different meshes, truncations and precisions. They share the implementation of the interval quadrature. They are internal checks, not independent reviews. Page 17 specifies the tails and comparisons. Neither the sampled translation tests in the research notes nor any optimization is needed for the proof.
