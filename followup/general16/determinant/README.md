# Stability of the integrality condition for few distances

[Six-page proof](stable.pdf) · [LaTeX](stable.tex) · [Source checks](stable_check.py) · [Log](stable.log) · [Plan](plan.md)

[Three intervals of angles](bands/README.md) gives a different estimate by a logarithmic determinant. It gives at most 77 common near contacts in one range, allowing intervals of squared distances. A 93-vertex graph passes all degrees of the specified spherical tests in the same angular ranges.

In $\mathbb R^d$, prescribe two **squared** distances $a<b$. Larman, Rogers and Seidel's integrality condition is that $b/(b-a)$ be an integer. It holds for a set realizing these two distances when its size exceeds $2d+1$, by Neumaier. See [Nozaki](https://arxiv.org/abs/0912.2387) and [Yeh and Yu](https://arxiv.org/abs/2106.09582) for background and extensions in the exact problem.

* Theorem 1 gives an explicit error bound at the same size threshold. Let $\eta$ be the root sum of squared deviations of the squared distances to their nearer target, counting ordered pairs and dividing by $b-a$. For $n\ge10$ and $2\eta<(2n)^{-4}$ the distance of the ratio to the integers is at most $\eta/\sqrt{n-1-2d}$. For smaller $n$ there is an additional inequality.
* Theorem 2 gives a different bound for any error level when $n>2d+4$, or $n>2d+2$ on a common sphere. The proof pairs algebraic conjugates in the spectrum of the label matrix. For many points one can use subsets, getting a constant of order $\sqrt{d\log d}$ on the root mean square normalized error.
* Corollary 5 treats several distances using [Nozaki's polynomials](https://arxiv.org/abs/0912.2387).
* If two sites in a packing in dimension sixteen have at least 90 common contacts, the mutual squared distances of these contacts have root mean square deviation exceeding 0.011 from the nearer of 4 and 6.44. The targets were suggested by a numerical fit. The estimate applies to any packing and is local.

The proof is by hand. Run `python -ISB stable_check.py | diff - stable.log` for a few regression checks including the numerical example and a comparison of the two ways of computing the compressed characteristic polynomial on small graphs. The short script is not part of the proof.

The [earlier minor calculation](../uniqueness/minor/README.md) concerns a specific distribution of distances. Here the points can have arbitrary real coordinates and the integer structure comes from the chosen labels. Both approaches leave the unrestricted density problem open.
