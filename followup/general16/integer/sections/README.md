# Two sheets over an eight-dimensional projection

**Further results.** [The weighted theorem](roots/README.md) removes the need to charge vacant positions. The [small-index theorem](torus/README.md) covers every horizontal period subgroup through index four when the first factor lies on the scaled grid.
[Ten-page proof draft](projected8.pdf) · [LaTeX](projected8.tex) · [Exact checks](audit.py) · [Output](audit.log) · [Development notes](plan.md)

At separation two in $\mathbb R^8\oplus\mathbb R^8$, impose **only** the following two conditions.

* The first factor has periods containing a copy of $\sqrt2 D_8$ or $\sqrt2(E_7\oplus A_1)$. These are the two types of index-two sublattices of $\sqrt2 E_8$.
* Distances between projections on the second factor have integer squares.

Then upper uniform number density is at most $1/16$, and this is sharp. The first coordinates can be arbitrary real vectors. No periods are needed in the second factor. In particular this covers arbitrary occupation on $(E_8\oplus E_8)/\sqrt2$ with either horizontal period subgroup. Global integer squared distances alone would not ensure the second condition. No result here forces the periods in general.

**[A finite-range improvement](local/README.md)** uses the second condition only through distance 320. It allows unrelated grids in distant regions and gives an explicit defect loss.

## The eight-dimensional theorem

For a multiset in dimension eight with integer squared distances, forbid triples of occurrences all mutually within distance one. Then the upper uniform number density is at most **two**. Above $32/\sqrt{257}$ the entire multiset lies in one translate of a rotated copy of $E_8/\sqrt2$. Periodic equality means precisely a multiset sum of two translates of possibly differently oriented copies of $E_8$ in a common such grid. The two sheets can overlap.

1. On the scaled grid use a weight of sixteen for each occurrence at the center and one on each unit step. At a vacancy the positive-product graph of the neighbors has no triangle. The first two moments give a total weight at most 32. Equality gives opposite occurrences in pairs.
2. On a general grid the roots reduce the problem either to a sparse complement or to matching clique and coloring bounds. The latter uses [Viazovska's theorem](https://arxiv.org/abs/1603.04246), including its strict sign for noneven squared lengths above two.
3. At periodic equality the opposite pairs yield periods and the remaining problem is binary. Count length-two paths in the graph on the 256 labels to find one full singular four-flat. Removing it leaves another.
4. The horizontal tori admit no triple at mutual distances at least $\sqrt3$. This is a parity estimate for $D_8$ and a comparison with the nonzero dual class for $E_7$. Hence keeping one projected occurrence per horizontal orbit gives just the hypothesis of the eight-dimensional theorem.

Run the optional arithmetic cross-check in this directory.

~~~sh
python3 -ISB audit.py | diff -u audit.log -
~~~

It verifies the exceptional root counts, determinant comparisons, the rational simplex cuts in the seven-dimensional calculation, and the binary coset and reflection facts. The proof does not depend on a solver. Independent review of the arguments is welcome. The [preliminary slice LP](project.log) is a different test and is not used.
