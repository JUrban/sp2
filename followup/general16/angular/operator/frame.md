# A cubic inequality for the contact directions at a site

[Earlier obstruction](../../edge/README.md) · [First computation](test.py) · [Output](test.log) · [Second computation](cross.py) · [Output](cross.log)

For a packing in dimension sixteen, take a center and its contact
directions $x_1,\ldots,x_n$. Thus $|x_i|=1$ and $t_{ij}=x_i\cdot x_j
\le 1/2$ for distinct indices. The following holds also for any subset
of the contacts. Define
$$
 A=\sum_i x_i x_i^\top,\qquad B=A-\frac n{16}I,\qquad
 V=\operatorname{tr} B^2,\quad U=\operatorname{tr}(AB^2).
$$

**Proposition.** We have
$$
  A\preceq776I,\qquad 0\le U\le776 V .
$$
In particular this gives a linear inequality on the arrays of
the earlier obstruction. All four rational examples there fail
the new inequality, even though they pass the stated center and
edge matrices through every harmonic degree.

## Proof of the operator bound

Consider the polynomial
$$
 f(t)=\frac{12}{697}(2t-1)(264t^4+352t^3+96t^2-12t-3)^2.
$$
It is nonpositive on $[-1,1/2]$. It takes value 8364 at one.
Its coefficients in the normalized zonal basis in dimension sixteen,
in increasing order, are
$$
 1,\quad \frac{548}{41},\quad\frac{3213}{41},\quad\frac{1702880}{5863},
 \quad\frac{30532}{41},\quad\frac{8272800}{5863},\quad
 \frac{80940}{41},\quad\frac{1070688}{533},\quad
 \frac{56430}{41},\quad\frac{248292}{533}.
$$
The first computation checks this identity at ten distinct points
by the three-term recurrence.

Write $a=3213/41$. The addition theorem, keeping just degrees zero
and two, gives
$$
 n^2+a\frac{16}{15}\operatorname{tr} B^2
  \le \sum_{i,j}f(t_{ij}) \le 8364 n
$$
because $P_2(t)=(16t^2-1)/15$. For any unit vector $e$ we have
$e^\top Be=\langle B,ee^\top-I/16\rangle$ since $B$ has zero trace.
The other factor has squared norm $15/16$. Cauchy therefore gives
$$
 e^\top A e\le \frac n{16}+\frac{15}{16}
      \sqrt{\frac{n(8364-n)}a}
 \le \frac{8364}{32}\left(1+\sqrt{1+225/a}\right)<776 .
$$
For the second inequality use the two-dimensional Cauchy inequality
on $(2n/8364-1,2\sqrt{n(8364-n)}/8364)$ of norm one.
Thus $0\le\operatorname{tr}(AB^2)\le776\operatorname{tr} B^2$
by positivity of $A$ and $B^2$.

## How to apply this before knowing the number of contacts

With all indices ordered and repetitions included,
$$
\begin{aligned}
 V&=\sum_{i,j}(t_{ij}^2-1/16),\\
 U&=\sum_{i,j,k}\left[t_{ij} t_{jk} t_{ki}
        -\frac{t_{ik}^2+t_{jk}^2}{16}+\frac1{256}\right].
\end{aligned}
$$
In particular no fixed cardinality is needed. The expressions for
$V,U$ are linear in the counts of one, two and three contact directions.
These involve at most four packing centers including the root.
The operator bound on a real configuration is the additional input.

A squared chord $s$ corresponds to product $1-s/8$. Use the arrays
from Section 2 of the [earlier paper](../../edge/barrier/barrier.pdf).
A single direction uses the mass $X_4$, two distinct directions
use $T(4,4,s)$, and three distinct directions use the entries
$Q(4,4,4,s,t,u)$ corresponding to the three chords. Repeated indices
in the sums use the lower-order entries and product one for identical
indices. With angular brackets for these linear evaluations we get

| Input | Strict lower bound for $\langle U\rangle/\langle V\rangle$ |
|:---|---:|
| contact | 1159.775 |
| weighted | 1043.745 |
| second | 1078.753 |
| balanced | 1432348 |

All four denominators are positive. Scaling any of these arrays by
mixing with the empty array preserves this obstruction. Run the
following checks here with Python, with assertions enabled.

~~~sh
set -eo pipefail
python -ISB test.py | diff -u test.log -
python -SB cross.py | diff -u cross.log -
~~~

The second evaluation groups the distinct triples by their three
chord labels and counts the three collision types explicitly. The
first expands all permutations of the tetrahedron. These tests are on
particular arrays. Separating them alone gives no new numerical
upper bound on packing density or on the kissing number.
