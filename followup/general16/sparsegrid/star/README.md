# The second shell of Barnes–Wall has packing capacity 512

[Research draft](star.pdf) · [TeX](star.tex) · [Problem and original plan](plan.md)

Of the 61,440 Barnes–Wall vectors of squared length six, at most **512** can be chosen with pairwise distances at least $\sqrt8$. This uses the lattice with minimum length two. An explicit coset construction attains the maximum. Equivalently, on the [reciprocal grid](../torus.pdf) use the vectors of squared length three and require pairwise distances at least two.

The key extra variable records whether the antipode of a chosen point also belongs to the subset. The proof combines 948 squared linear forms and 23 counting identities with integer coefficients. Two implementations give the same strictly negative upper bound on this nonnegative quantity for any putative subset of size 513. They were written in the same project. External review remains desirable.

[Classification at equality](maximum/README.md) includes every system of 256 real lines with absolute cosines at most a third, even without any lattice hypothesis.

## Verification

Run the following commands from this directory. The programs read the same [tree choices](trees.txt) and [integer certificate](certificate.txt). The numerical optimization is unnecessary for verification.

~~~sh
g++ -std=c++20 -O3 check.cc -lgmpxx -lgmp -o /tmp/star16
/tmp/star16 trees.txt < certificate.txt
python -B cross.py
~~~

* The [permutation check](check.cc) uses a 64-bit Linux system with GCC supporting signed 128-bit integers and the GMP development files. The [log](check.log) includes a check of the construction.
* The [coordinate check](cross.py) uses NumPy, SciPy and python-flint. It verifies all coordinate actions and uses arbitrary precision for the Gram products. See [the second log](cross.log).
* Both give the final integer $-4348032614176346096947284$, allowing the worst case for every positive error separately. No estimates of precision for eigenvalues of numerical matrices are required.

## Why this problem

For a separated subset of the reciprocal grid with no periodicity assumptions, let $n_i$ count occupied sites at squared distance $i$ from a vacant site. If $16n_2+n_3\le512$ everywhere, direct counting proves sharp density on that grid. The present paper proves this when $n_2=0$. The inner shell has capacity 32 by the orthoplex bound. Both counts are needed when the two shells occur together.
The [mixed shell paper](../mixed/README.md) gives configurations of weight 528 and two partial upper bounds. It rules out this particular pointwise approach.
