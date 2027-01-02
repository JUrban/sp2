# A uniform gap for the three-point bound in dimension 16

**January 2 update.** A [shorter and stronger construction](../torus/README.md) now obstructs the Cohn–de Laat–Salmon bounds through six points. The stronger test using arbitrary squares of pair counts remains open in Euclidean space.

[13-page proof with all input data](triples.pdf) · [LaTeX](triples.tex) · [Original plan](plan.md)

## Result

At minimum distance two, the full Euclidean three-point bound $\Delta_{3,\mathbb R^{16}}$ of [Cohn, de Laat and Salmon, Definition 2.2](https://arxiv.org/abs/2206.15373) exceeds **1.032 times the Barnes–Wall density**. Its center density output must exceed $129/2000=0.0645$. The target is $1/16=0.0625$.

This concerns the **strengthened** version that allows compensation between the three vertices of a triangle and has no truncation. It includes their Theorem 1.1 at every radius. Corollary 3 gives a quantitative bound for the corresponding compact packing graph on any region of positive volume, even with no translation symmetry of the kernel.

This is a limitation on a method for upper bounds. [A rigidity argument](../../round/rigid/README.md) excludes this witness even as a weak limit of averaged packing data. A shorter [determinant argument](../minor/README.md) proves a bound of 52 on common contacts under the pair restrictions. The two counts requested by this witness exceed 66 and 57. It leaves the optimal density of arbitrary packings open. In particular it says nothing definitive about methods using a fourth point, lattice closure, or constraints beyond these kernel tests.

**A test beyond this program.** [The variance inequality](../probe/README.md) rules out this particular witness using just pair and triangle data, even with smooth functions. A refit passes the checks here and the projection of that test onto arbitrary radial neighbor counts below 3.2.

## Reproduce

From this directory use Python 3.10+ without optimization flags. The following combination needs only the Python standard library. The scalar script imports arithmetic routines from [the neighboring directory](../allradii/check.py).

~~~sh
python3 certificate.py
python3 plain.py --workers 4
~~~

An independent implementation of the operator test requires python-flint and NumPy. Either operator implementation suffices with the common scalar and high-degree check.

~~~sh
python3 operator_check.py --workers 4
~~~

* [certificate.py](certificate.py) verifies the radial parameters, the scalar Fourier enclosure at every frequency, and the estimates in every harmonic degree from 48 on.
* [plain.py](plain.py) uses 324 and 204 quadrature nodes and integer intervals. It isolates the roots with sign changes, integrates powers of the cosine and converts them to harmonic moments. The final matrix comparisons use integers. [Output](plain.log)
* [operator_check.py](operator_check.py) uses 320 and 200 nodes, Arb interval arithmetic and the normalized Gegenbauer recurrence. It reduces each of the 48 integral operator inequalities to three exact integer matrix tests. [Output](verified.log)
* The input file [data.txt](data.txt) contains $10^{12}d$, seven entries $25a_i$, seven entries $10^6 m_i$, then $10^{10}w_{ijk}$ in lexicographic order over $1\le i\le j\le k\le7$. One line per pair $(i,j)$, as in Appendix A.
* The numerical steps in the two operator programs only propose numbers. Every proposal used in the proof is checked. No optimization package or saved solution matrices are needed. Both implementations were written here. The proof and programs still need outside review.

## How it works

The witness gives the same measure to all six orderings of a triangle. Beyond the seven inner spheres the radial profile is uniform. Take the product of the three side profiles with the geometric Jacobian and change only the 84 weights at triples of inner spheres. Positivity on functions on the exterior follows from Fourier positivity with margin. A trial function for each shell controls interaction with the exterior, and an exact residual estimate pays for the error in these trials.

The [previous two-sphere argument](../allradii/README.md) is shorter and applies to the pointwise sign in Theorem 1.1. The proof here uses different data, catches the cyclic sum, and needs no input bound from the two-point literature.
## Optional numerical discovery

Run [discover.py](discover.py) in a fresh directory with NumPy, SciPy, CVXPY and Clarabel. First choose a radial measure at center density 0.06251 by a linear program with radii from 2 to 3.2 at spacing 0.04, seeking a Fourier transform near one. The seven sites emerge from that search. Holding those data fixed, sample an exterior operator on 90 nodes and optimize the symmetric corrections through degree 14 after subtracting 0.04 times the identity. The Schur complement has a negative eigenvalue below −0.29 before correction. With the corrections the sampled minimum is about 0.008. Scale all masses to raise the density to 0.0645 and round to the integers in the appendix.

The discovery run reproduced data.txt byte for byte in the original environment. Different numerical libraries may give different answers. Only the subsequent exact and interval checks prove the inequalities.
