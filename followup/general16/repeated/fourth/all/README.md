# Quarter squared distances in dimension sixteen

[12-page proof](quarters.pdf) · [LaTeX](quarters.tex) · [Verification script](check.sh) · [Two-grid input](../third/README.md)

**Result for review.** Let $P$ have separation at least two in dimension sixteen. Write $d=|x-y|^2$. Assume every $4d$ is integral, with either $\sin(\pi d/2)\le0$ throughout or $\sin(\pi d/2)\ge0$ throughout. Then the upper uniform number density is at most $1/16$, giving the sharp ball density bound $\pi^8/(16\cdot8!)$. If any $4d$ is odd, the density is strictly below $1599/1600$ of Barnes–Wall density.

No grid, periods or membership in a fixed lattice are assumed. The common sign restriction remains. For the complementary sign $\le0$, allowed squared distances start at four, followed by quarter-integers in the closed intervals $[6,8],[10,12],\ldots$. The general sphere packing problem remains open.

## Review order

1. [Counting endpoints](count.md) gives a bound for one sign test per point of any dyadic order, using the elementary divisors of the character group. Measuring the pairing modulo one on both sides controls the total number of bits from the ranks of the three selections. These arguments are Sections 2–3.
2. [Local selection costs](reduction.md) for all maximal even lattices in Sections 4–7. The main new issue is how a degenerate binary pairing affects the last bit of the squared distance. At the top the paired lifts in the [two-grid proof](../third/selections.pdf) are used on an even block nonsingular modulo two. For this application the finite calculations of that proof enter only when the maximal lattice is already unimodular.
3. [Determinant eight](eight.md) in Section 8. Among 512 triples of ranks, eight need a further estimate. Control every label of minimum price simultaneously. Too many independent tests of that price would remove high-order characters from the ambient group. The resulting occupancy bound gives the contradiction.
4. [Earlier inputs](../../anchor/phase/quarter/README.md) include a density cutoff on one even subset and [an occupancy bound at determinant eight](../../half/half.pdf). The case with no odd quarter uses [the half-integral theorem](../../half/cover/README.md).

## Reproduction

Run the following in this directory with assertions enabled.

~~~sh
set -eo pipefail
python3 -ISB bounds.py | diff -u bounds.log -
python3 -SB eight.py | diff -u eight.log -
python3 -ISB audit.py | diff -u audit.log -
~~~

The three local checks use only the Python 3.10+ standard library. The second imports the first. The third is separate, computing the character maxima by enumeration and bounding the discarded masses by intervals. To include 66 earlier comparisons in the same research tree, run

~~~sh
bash check.sh
~~~

This broader check uses Bash, diff, Python 3, SymPy and NumPy. A successful run checks arithmetic and reproducibility. The mathematical arguments still need independent review.
