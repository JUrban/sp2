# Two independent exterior tests

[Ten-page proof](faces.pdf) · [LaTeX](faces.tex) · [Development notes](plan.md) · [Opposite pairs](../pairs/pairs.pdf)

Consider two-separated sites in sixteen dimensions whose squared distances $d$ satisfy $2d\in\mathbb Z$ and one weak sign of $\sin(\pi d/2)$ throughout. The rank here is the rank of the binary polar form $4x\cdot y\bmod2$ on the difference lattice modulo twice that lattice.

**Rank four.** Upper uniform packing density is strictly below $3199/3200$ times the Barnes–Wall value $\pi^8/(16\cdot8!)$. This also holds in nonsplit rank six with zero quadratic form on the polar radical.

**Every positive rank.** At or above that threshold, four sites must have all six squared distances integral, with independent classes of the three differences from one of them. One can test this independence using only the matrix of nonintegral squared distances. Subtract the row of the first site modulo two from each of the other three rows. The resulting three vectors must be independent. The proof shows more. Every outer selection in the paper accepts classes of affine dimension at least three. In combination with the [first reduction](../README.md), any remaining violation has polar rank $6,8,10$ or $12$ and lies in one of two half grids.

## What changes in the proof

An integer subset with accepted classes spanning a plane supplies two independent exterior tests. We arrange for the number of these surviving on a smaller even subset to equal the number of independent characters producing quarter turns.

* If both survive, each detected root sees two of the three possible groups. Bounding each group using the [opposite pair bound](../pairs/pairs.pdf) forces enough mass on every detected root to use that bound a second time.
* If only one survives, roots in common with the odd-neighbor tests carry extra unpaired steps. A single active $E_8$ factor also forces 56 unpaired directions invisible to the rotation test.
* With no quarter turns, split by two further binary tests. A sharper count of the odd mass on a smaller lattice uses both a signed cut and the count in one root direction. This last estimate is also used for one surviving test.

## Checks

From this directory use Python 3.10 or later with its standard library.

~~~sh
python -ISB prices.py | diff -u prices.log -
python -ISB independent.py | diff -u prices.log -
python -ISB bounds.py | diff -u bounds.log -
~~~

The two price programs use binomial sums and explicit binary words respectively. Each checks 17,856 lists for each of the three ranks of surviving tests. The last program checks the numerical implications with rational arithmetic, including the $1/12800$ margin at the switch to the second opposite-pair bound. The proof and all its dependencies remain research drafts.
