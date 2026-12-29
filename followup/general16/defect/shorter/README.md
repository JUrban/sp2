# A local 11.6 distance test

[Eight-page proof](shorter.pdf) · [TeX source](shorter.tex) · [Ordering lemma](../order/order.pdf) · [Earlier local comparison](../../../solo16/annulus/partners/README.md)

## Result

Normalize the minimum separation to two in $\mathbb R^{16}$. Allow only squared distances $4,6,8$ strictly below ten. At each center with more than $3900$ contacts impose one further condition. The squared distance between any two of those neighbors lies outside $(10,11.6)$. **The upper number density is at most $1/16$, sharply.** No lattice, periodicity or common orientation is assumed.

* Theorem 2 is a result on an individual sphere. For $n$ vectors of norm two with distinct products in $[-4,-1.8]\cup\{-1,0,1,2\}$ there are at most $4320$ vectors. With $U$ vectors lacking their opposites, $n(4320-n)\ge150U$. At size $4319$ the star has a unique completion.
* Theorem 3 allows a small positive tolerance, with no numerical value claimed, and a local alternative based on a weighted count. The ball stability and periodic equality statements in [Contact segments](../../../solo16/annulus/segments/segments.pdf) apply.

The previous [local condition](../../../solo16/annulus/partners/partners.pdf) reached 11.86. The [global condition](../../directed/directed.pdf) reached 11.75. The general problem still requires removing the hypotheses on distances.

## Why the range changed

The [ordered product argument](../order/README.md) bounds how many rows of a Gram matrix can contain a first nonintegral entry. A random direction converts this into two inequalities comparing exceptional pairs with certain triples. At the optimization stage the sign test can be imposed after summing over the three choices of center. Including the discrete products in the same kernels is important. The resulting inequalities suffice with the earlier two-shell polynomials.

## Checks

From this directory use Python 3.11 or later with assertions enabled.

~~~sh
python3 -B replay.py
python3 -B replay.py --primary --tables --earlier
~~~

The first uses only the Python standard library. The second runs both checks and includes the prerequisites via the [partners replay](../../../solo16/annulus/partners/replay.py). Install python-flint for **--primary** and pdftotext for **--tables**. Running only the added tests is faster. Omit **--earlier** to skip earlier papers. Both commands include the ordered product test. Checking just the 21 new polynomial certificates takes less than a minute here even with both verifiers. These are internal checks. Independent mathematical review would be valuable.

| Inputs | First calculation | Second calculation |
|---|---|---|
| [Thresholds](../order/scores.json) | [Polar](../order/caps.py) · [log](../order/caps.log) | [Conditional](../order/slices.py) · [log](../order/slices.log) |
| [Marked pair](planes.json) | [Sturm](plane.py) · [log](plane.log) | [Bernstein](plane.py) · [log](plane_cross.log) |
| [Cyclic kernels](kernels.json) | [Expansion](test_rows.py) · [log](rows.log) | [Interpolation](cross_rows.py) · [log](cross_rows.log) |

## Discovery

The optional numerical search needs NumPy, SciPy, python-flint, CVXPY and Clarabel. Use one numerical thread throughout. The three commands below fit the score tables, the marked pair table and kernel row zero, respectively. Supply a list of zero-based indices for additional rows.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B ../order/find_scores.py
python3 -B plane.py --search
python3 -B discover.py 0
~~~

In each kernel row the **fit** field gives the parameters of the original optimization, separated by underscores. They use the order in Section 6 of the paper. Once a row works on the continuum the same polynomial can work on a wider range of counts or with a smaller charge for the marked pair. Keeping those wider ranges led to 21 rows. The **parameters** field gives the bounds used in the proof. Only the exact checks on the final data are needed for the proof.
