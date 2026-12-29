# Fourwise uniform lifts on the Hamming grid

[Seven-page draft](columns.pdf) · [LaTeX source](columns.tex) · [Contact inequalities and plan](plan.md) · [First test](weights.md) · [Earlier four-step proof](../paired/README.md)

**[The full eight-step cell](eighth/eighth.pdf)** · [Tests and proofs](eighth/README.md). With this grid and these periods the density is at most 1.022662 times the target for arbitrary occupation. The sharp bound follows if sufficiently few of the squared-distance-ten pairs occur alongside certain contact triangles. The local part needs no periods. It uses two projected shell counts and a separate determinant argument for odd products.

Consider arbitrary occupied sites of the Hamming grid $H$ modulo eight steps in each coordinate, with squared separation eight. Over each site modulo four, use sixteen bits to say which coordinates get another four. The condition on each occupied fiber is that its choices restricted to **any four positions** have the same number of occurrences for all sixteen patterns.

* The sharp bound is $2^{36}$ out of $2^{43}$ sites. Equality forces all four-step translations, all translations by twice affine words and all squared distances divisible by four. There is also a stability estimate. Divide the coordinates by $\sqrt2$ to obtain unit ball packings with sharp density $\pi^8/(16\cdot8!)$ under these conditions.
* A sufficient period condition is given by any binary subspace with dual minimum distance at least five. [Page 2](columns.pdf#page=2) gives an example with cell size at least 128 times that of the older four-step cell. The fibers need not be linear and can follow different rules.
* Two [local inequalities](columns.pdf#page=2) split the contact count of 4320 and require no periods. A scalar test can then put separate prices on the two counts. This extra input is outside the earlier scalar obstruction.
* [Page 5](columns.pdf#page=5) gives an inequality for the full eight-step cell without the fiber condition. A counterexample on that cell would have to put enough Fourier energy on eighteen exceptional types of frequencies. We have no proof of the sharp bound for the full cell, for arbitrary occupation on $H$ with no periods, or for general packings.

## Replays

From this directory use GCC with C++20 and Python 3.10+ with NumPy. Keep assertions enabled.

~~~sh
set -eo pipefail
g++ -std=c++20 -O3 -march=native -Wall -Wextra -pedantic test.cc -o /tmp/columns-test
/tmp/columns-test | diff -u test.log -
python3 -IB direct.py | diff -u direct.log -
~~~

[First code](test.cc) · [First log](test.log) · [Second code](direct.py) · [Second log](direct.log)

The first computation marks all ternary words under three generating permutations and uses binary Walsh transforms. In the first log, each exception row lists the masks $U,K$ in decimal using bit indices 0 to 15, the orbit size, the number of negative rows out of 2048 and the two integers $a,b$ for the least value $(a+b\sqrt2)/134400$. This last value is for the weight before adding the odd-distance penalty.

The second computation generates the full affine group and uses stabilizers, the opposite choice of free bits for the Hamming code, all 6763 terms before combining like weights and direct character sums. It checks the eigenspaces for the additional penalty too. Both computations gave 2,039,808 sign tests over 996 representative pairs. They were written in the same project. An outside review would be useful.
