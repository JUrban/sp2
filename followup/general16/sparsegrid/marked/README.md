# A factor below 1.029653 on the reciprocal Barnes–Wall grid

[Proof](marked.pdf) · [LaTeX](marked.tex) · [Primary check](check.cc) · [Integer output](check.log) · [Second calculation](cross_mark.py)

Any unit ball packing on the reciprocal grid $G$ has upper density at most
$$
 \frac{318155493413145054794783550976}{308993143599598516790544390921}\frac{\pi^8}{16\cdot8!}.
$$
The same conclusion holds if all centers lie within distance $W<(2-\sqrt3)/2$ of one isometric copy of $G$. No periods, exclusions of phases, or hypotheses on contacts are required. The unrestricted Euclidean problem remains open.

The proof adds two linear inequalities to the [earlier four-shell method](../five/README.md). In a cap around a candidate contact the total projection on a marked second contact is at most twelve in inner product units. The grid intervenes only for seven occupied positions in this lemma. The paper gives a real seven-point configuration showing why Euclidean projection alone cannot give twelve. The new density bound beats even the optimum over all pointwise linear tests of squared radius three, whose factor is at least $512/497$.

## Reproducing the proof

Keep the adjacent directories [mean](../mean/) and [five](../five/) in place. From this directory on 64-bit Linux with GCC and GMP development files run

~~~sh
set -eo pipefail
tmpdir=$(mktemp -d)
g++ -std=c++20 -O3 -Wall -Wextra check.cc -lgmpxx -lgmp -o "$tmpdir/mark16"
"$tmpdir/mark16" | diff -u check.log -
~~~

The C++ test first checks the threshold inherited from the earlier four-shell proof and then the new one. It generates the grid sites by group orbits. For a second implementation using direct coordinates, forward transport, opposite order of the two arguments in each new triangle, and distance in place of inner product run `python -B cross_mark.py` with NumPy, SciPy and python-flint.

The [second calculation](cross.log) obtained the same constant, the same count and total of positive coefficients and the same exact fraction. Both implementations are part of this project. External review would still be valuable.

The four inputs have the following SHA-256 digests.

~~~
2774d9cf492cb30d6cdf423e7129b89c8b33e65fe7fb24b3166816a5fa328925  certificate.txt
bd2fdfe125a77d6f1f6e99826d566106f286669cf1b07f0430ef961297885941  multipliers.txt
57b40162ab4228ca9a34a296447f4edec1825d1e0a537fa524242729d168065b  ../five/cells.txt
24b744d0172ba7243a01ca532d628ced1cc9eaaedfbd60825f8c11b294b19678  ../mean/trees.txt
~~~
