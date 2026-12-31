# Quarter-integral pairings in the short spectrum

[Five-page paper](quarter.pdf) · [LaTeX](quarter.tex) · [Example](angle.md) · [Integer check](check.py) · [Output](check.log) · [Independent solve](cross.py) · [Output](cross.log)

For a packing of unit balls in dimension sixteen use the support of the Fourier transform of its counting measure, or the support of limiting diffraction along balls. Assume

* $4u\cdot v\in\mathbb Z$ for pairs of frequencies of squared length below $3.786$,
* every squared frequency through $12.5$ is integral.

Then the number density is at most $1/16$, giving the sharp ball density $\pi^8/(16\cdot8!)$. In the first version periodicity of the set is also a conclusion. In the diffraction version the bound applies to the density along the selected balls. [Two different extended Hamming codes](angle.md) give an equality example with a pairing of $7/4$ on the first visible sphere. This shows why the earlier [half-integral test](../short/short.pdf) alone misses some optimal packings.

## How the gap closes

* By [period recovery](../short/README.md) one can work with periods $L$ for which $E=2L^*$ is even. If the Gram matrix of $E$ has rank $2s$ modulo two, the number $n$ of sites per period satisfies $11n>2^s$. The argument uses orthogonality forced by invisible frequencies, a character matrix of norm $2^s$ and a lower bound on the fraction covered by a ball on a flat torus.
* Thus if the number density $\rho$ exceeded $1/16$, the integer $2^{24}(16\rho)^2=n^2\det E$ would exceed $2^{24}$ by at least 160. Here the determinant is the Gram determinant.
* A degree-69 linear programming certificate forces this excess below 104. This is a case where an approximate bound can be made sharp by an arithmetic argument.

The proof is conditional. There is no derivation of the hypotheses from density. Also see the [radial test to squared frequency 36](../../inertia/packets/README.md) without a restriction on angles.

## Reproduction

Run in this directory with assertions enabled.

    python -ISB check.py | diff -u check.log -
    python -B cross.py | diff -u cross.log -

The first script uses the Python standard library. The second uses python-flint 0.9.0. It constructs the polynomial from scratch using the Fourier transform of monomials by differentiation in the Gaussian scale, and factors the 103 possible positive excesses directly. All signs and comparisons are exact. Both scripts check arithmetic in the proof. The torus estimate and the geometric reductions require independent mathematical review.
