# From a mixed vacancy to a signed circuit

29 December, 00:04 UTC.

The constant-vector test on the old numerical optimum gave $\mathbf1^t B^2\mathbf1/m$ around 1.085 after weighting the empty sites by the inner population. Adding the missing inequality only moved the factor from 1.03252 to 1.03244. Work directly with two adjacent empty sites.

Use coordinates scaled by $\sqrt2$, in which the squared separation is at least eight. In the integer part of the rotated grid the parities have even weight and zero index sum. All indices are in $\mathbb F_2^4$. At the midpoint of two empty sites differing by $2e_i$ the common conflicts off the axis are signed triples and signed five-sets in the other fifteen coordinates. After translating the index labels by $i$ their sum is zero. In the five-set family the projected inner products are at most one. A coset construction gives 96, a two-point relaxation allowed more than 112, a three-point relaxation appeared to stop just above 98 and splitting according to the antipode still appeared to allow 97. None of these numerical experiments is needed for the proof.

## A descent that works

At a fixed signed coordinate of one of those five-sets, deleting it leaves signed four-sets in fourteen coordinates. Now all products are nonpositive. Each support adds to the same nonzero label $p$. There are 896 candidates. At most sixteen can occur. The argument combines a Gram rank test and four clique searches. Thus five times the number of signed five-sets is at most $30\cdot16$. The previous 96 target follows. This can in turn be used for a mixed inner and outer count when the inner points are axes and the outer points are integral in the same frame.

## How this gives a density result

Consider packings in $\mathbb Z^{16}$ with squared separation eight. Allow as parities every affine binary function and every word of weight six and zero index sum, together with all its translates by affine functions. There are $32+896$ parities. There is no assumption on the dependence between choices of lifts or on periods. A site with parity an affine word changed at index $i$ can receive at most one occupant at distance one in direction $\pm e_i$ or 96 with squared distance five that agree with the site in coordinate $i$. These alternatives exclude one another. Each affine occupant has 32 contributions, each nonaffine one $16\cdot6\cdot32=3072$ contributions. This gives the target $1/4096$ per unit volume in these coordinates.

We still need the other parities. In particular a nonaffine shallow word has four nearest affine words, differing on four disjoint planes. The corresponding charge to signed triples would need a simultaneous bound $24b+e\le96$ with $b$ triples and $e$ five-sets. Four signed versions of one triple can coexist with a five-set on a disjoint support, so this extension fails directly.

An alternative mixed test adding half-integer points also fails. With one signed five-set the outer charge is one. With half-integers the reduced condition on a sign vector of length fifteen is that its product with each selected five-set be at most one and with other sign vectors at most minus one. Its charge would be six. Take six supports for the five-sets, any two meeting in one coordinate, and all 16 sign patterns with an even number of minus signs on each. Add the all-positive sign vector and the six vectors positive on one support and negative off it. After discarding the conflicting five-sets one retains sixty, for total charge $60+7\cdot6=102$.
