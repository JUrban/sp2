# Increasing weights under projection

[Preliminary theorem and polynomials](README.md) · [First check](boost.py) · [Independent check](again.py)

## Result

Let $11\le d\le16$, $s=1/(18-d)$ and
$$
 \phi(x)=\frac{x(26-x)}{312},\qquad c=s+(1-s)\phi(1).
$$
Suppose a nonempty finite set of unit vectors in $\mathbb R^d$ has
weights $0<w_i\le1$. Write $a_i=1-w_i$. Assume the products between
distinct vectors satisfy
$$
 t_{ij}\le s+(1-s)\phi((a_i+a_j)/2).
$$
Then $M=\sum_i w_i$ and $r=\sum_i w_i a_i/M$ satisfy
$$
 M\le H-(H-T)r .
$$

| $d$ | $s$ | $H$ | $T$ |
|---:|:---:|---:|---:|
| 11 | $1/7$ | $858/19$ | 34 |
| 12 | $1/6$ | $125/2$ | 42 |
| 13 | $1/5$ | 104 | 96 |
| 14 | $1/4$ | 210 | 206 |
| 15 | $1/3$ | 576 | 543 |
| 16 | $1/2$ | 8313.780841 | 5427 |

The cap result in dimension 15 is strict at 576. No support bounds
are needed here. At $d=16$ the value of $H$ is strictly larger than
the rational ratio in the first check, making that row strict as well.

**Application to packings.** At any center in dimension sixteen, set
$w_i=(1-3x_i)_+$ at squared distance $4+x_i$. Discard zero weights.
Then $M$ satisfies the last row. For any one of these neighbors the
other neighbors within sixty degrees have total weight strictly below
576. At each such edge of angular product $t\ge1/2$, the weight of the
other endpoint can even be increased to
$$
 \min\big(1,w_i+\beta\,\phi^{-1}(2t-1)\big),\qquad
 \beta=\frac{2027975}{3796416}>\frac12
$$
when estimating this sum. The stronger bound $576-33r$ holds with
$r$ taken over these increased weights if the list is nonempty.

Indeed the angular product between two neighbors is at most
$\frac12\sqrt{1+(x_i+x_j)/4}$. Set $x=3(x_i+x_j)/2$. For $0\le x\le1$
we have
$$
 (1+\phi(x))^2-1-x/6=x^2(1-x)/1872+x^4/312^2\ge0.
$$
This proves the product condition.

## Why the weights can increase

Let $d\ge12$. Fix a vertex and take any of the other points with
products $u_j\ge s$ with that vertex. Write
$$
 u_j=s+(1-s)\phi(b_j),\qquad
 \beta=\frac{25}{26}\frac{2(s-c^2)}{1-s^2}.
$$
We have $b_j\in[0,1]$ and $0<\beta<1$. After projecting off the
vertex and normalizing, increase weights to
$w'_j=\min(1,w_j+\beta b_j)$. The resulting vectors satisfy the
product condition in dimension $d-1$ with these new weights.

To prove this fix $t=t_{jk}$. In the rectangle $s\le u,v\le c$,
the derivative in $u$ of
$$
 \frac{t-uv}{\sqrt{(1-u^2)(1-v^2)}}
$$
equals $(tu-v)/((1-u^2)^{3/2}\sqrt{1-v^2})$ and is at most
$-(s-c^2)/(1-s^2)^2$. The same holds for the other derivative.
Put $s'=s/(1+s)$ and $m=(a_j+a_k)/2$. The new product is at most
$$
 s'+(1-s')\left[\phi(m)-\frac{s-c^2}{1-s^2}
                      (\phi(b_j)+\phi(b_k))\right].
$$
The new mean deficit $m'$ decreases by at most
$\beta(b_j+b_k)/2$. Since $\phi'\le1/12$ and
$\phi(b)\ge25b/312$, the bracket is at most $\phi(m')$.

## Paying for products above the old threshold

Use exactly the polynomials of the [preliminary proof](README.md)
normalized to have constant zonal coefficient one. Keep the notation
$f$ and put $F(x)=f(s+(1-s)\phi(x))-f(s)$. They are increasing
on $[s,c]$. At $d=11$ the checked inequality
$F(x)\le xF(1)$ and $H F(1)<T$ give the first row as before.
For $d\ge12$ put $A=2F(1/2)$. The checks are
$$
 F(x)\le A x(1+\beta(2x-1)_+)\qquad(0\le x\le1),
 \qquad A H_{d-1}<T .
$$
For each pair with $t_{ij}>s$ write $t_{ij}=s+(1-s)\phi(b)$ where
$b\le(a_i+a_j)/2$. The increased weight at either end when
projected off the other satisfies $w'_j/w_j\ge1+\beta b a_j$,
since $\min(a_j,\beta b)\ge a_j\beta b$. Also $a_i a_j\ge(2b-1)_+$.
Therefore
$$
 w_i w_j f(t_{ij})\le w_i w_j F(b)
 \le \frac A2(w_i a_i w'_j+w_j a_j w'_i).
$$
Summing over ordered pairs, apply induction to each projected list
to bound the sum of its increased weights by $H_{d-1}$. Restore the
diagonal and apply spherical harmonic positivity to get
$$
 M^2\le H\sum_i w_i^2+T\sum_i w_i a_i,
$$
as required. Equality at 576 would require unit weights and is excluded
by the [same moment count](README.md).

## Verification

Run the two base checks first for the properties of $f$. Then run

~~~sh
set -eo pipefail
python -ISB boost.py | diff -u boost.log -
python -IB again.py | diff -u again.log -
~~~

The [first check](boost.log) uses exact Bernstein ordinates on the two
half intervals and on the whole interval at $d=11$. Only the standard
library is needed. The [second check](again.log) uses Sturm counts
after extracting roots at the endpoints. All comparisons are rational.
