# Signed costs through the whole first annulus

[Nine-page paper](ring.pdf) · [LaTeX](ring.tex) · [Rational slope check](rates.py) · [Log](rates.log)

**Volume test.** Sections 5 to 8 give the first variation for arbitrary small local changes of the reference contact stars, allowing different rotations and unbounded drift. Near Barnes–Wall this retains at least $807893/995328$ of the normalized loss in volume to first order. For every reference subject to the design and rigidity hypotheses, a correction using only observed triangles recovers $3901/4096$. It assigns part of the slack to each edge of squared length between five and six in proportion to its distance in square from six. The amount is capped by an explicit linear function. The correction handles compression of the second shell. The neighborhood in which the first-order statement applies is existential. The angular inequality and the permitted deduction from it require no reference at all.

In any finite packing of unit balls in dimension sixteen, put
$x_{ab}=(|a-b|^2-4)/2$ for distinct centers and $\ell_{ab}=(1-x_{ab})_+$.
All pair counts are ordered. For each pair $a,b$ put
$$
 m_j(a,b)=\sum_{c\ne a,b}(\ell_{ac}\ell_{bc})^j .
$$
Write $d=|a-b|^2=4+2z$, $X=4-d/2$, and define
$$
 R(d)=(X+4)^2X(X^2-1)(X^2-4)/46080,\qquad
 D(d)=128(6-d)(8-d)/d^5+z(1-z)/30\quad (4\le d\le 6).
$$
Extend $D$ by zero above six. Charge the pair
$$
 J_{ab}=R(d)
 \begin{cases}
  ((1-z)^5+z^5/2)m_6(a,b)& d<6,\\
  m_3(a,b)& d\in(6,8)\cup(10,12),\\
  m_6(a,b)&\text{otherwise}.
 \end{cases}
$$

**Theorem.** For $N$ centers,
$$
 \sum_{a\ne b} D(d) \le 4320 N+\sum_{a\ne b}J_{ab}.
$$
The theorem also holds per period, counting all images as neighbors. For balls of radius $r\ge1$ it holds with an additive $O(r^{15})$ when only the first index must be in the ball. Compared with [the first full-annulus inequality](../full/README.md), the left side increases, the two positive charges use the smaller $m_3$ in place of $m_1$, and the negative terms give credit on the other intervals. The legs range all the way to squared length six. No geometric hypothesis except separation enters the inequality.

## Proof

Use the eight normalized Gegenbauer lifts $T_k(x,y,d)$ of Section 2 of the [earlier paper](../full/soft.pdf), with squared legs $4+2x,4+2y$ and squared chord $d$. Thus $T_0=1$, $T_1=1+(x+y)/4-d/8$ and
$$
 (k+14)T_{k+1}=(2k+14)T_1 T_k-k(1+x/2)(1+y/2)T_{k-1}.
$$
Let $b_k$ be the coefficients with $R(d)=\sum b_k T_k(0,0,d)$, all positive and $b_0=1/4320$. For $0\le i\le4$ put $v_i(x)=\binom5i x^i(1-x)^{4-i}$. The upper number is five. The [data file](blocks.txt) gives the upper triangles in row order of eight symmetric matrices $M_k$ in units of $b_k/10^{11}$. Put
$$
 g(x)=(1+x/2)^4,\quad A(x)=(1-x)/g(x),\quad
 h(x)=v(0)^tM_0v(x)/b_0,\quad
 F(x,y,d)=\sum_{k=0}^7 v(x)^tM_kv(y) T_k(x,y,d).
$$

The rational checks establish positive definiteness of all the matrices, $(M_k)_{00}=b_k$, and the following inequalities. Use $0\le x,y\le1$ and $\epsilon=10^{-7}$.

1. $A(x)(2h(x)-A(x) F(x,x,0))\ge D(4+2x)$.
2. For $6\le d\le16+4x+4y$ put $e=2$ on the two positive intervals of $R$ and $e=5$ elsewhere. Then
$$
 F(x,y,d)+\epsilon(x+y)g(x)g(y)
       \le g(x)g(y) (1-x)^e(1-y)^e R(d).
$$
3. For $0\le z\le1$,
$$
 \sum_{\rm cyc} A(x)A(y)
 [F(x,y,4+2z)+\epsilon(x+y+z(1-z))]
 \le \sum_{\rm cyc} (1-x)^6(1-y)^6[(1-z)^5+z^5/2]R(4+2z).
$$

At each center sum $A(x)A(y)F(x,y,d)$ over neighbors through six, including the diagonal. Here $x,y$ denote the two leg parameters and $d$ the opposite squared distance. By the addition formula with radial multipliers, every degree gives a nonnegative sum. Projection in the $M_0$ inner product onto $v(0)$ gives a lower bound $U^2/4320$ for the constant part, with $U=\sum A(x)h(x)$. Complete the square at $4320$ and use the first inequality on the diagonal. This yields the claimed left side plus $\sum (U-4320)^2/4320$, bounded by $4320N$ plus the off-diagonal sums. In the latter, use the second inequality when $d>6$ since the chord bound follows from the triangle inequality. If all sides are at most six, group by triangle and apply the third inequality twice for the two orientations. The remaining terms sum to the charges $J_{ab}$. In both cases the nonnegative terms carrying $\epsilon$ can be kept on the left. The same proof works modulo periods or with a boundary allowance by separation, since every contributing triangle has bounded diameter.

## Verification

The [direct check](direct.py) multiplies the rational polynomials and uses the Bernstein routine from [the first certificate](../full/check.py). The [interpolation check](interpolate.py) uses the Python standard library. It solves for $b$ by interpolation and checks the leading minors by the permutation formula. In the diagonal test cancel $1-x$ and multiply by $g(x)^2$. In the cyclic test multiply by $g(x)g(y)g(z)$. For the four intervals in the second test substitute $d$ affinely between the endpoints using a parameter in $[0,1]$. Degree bounds are respectively 16 for the diagonal, $(16,16,16)$ for the cyclic condition and $(11,11,7)$ for each of the first three chord conditions, increasing to $(16,16,7)$ for the last. For example $F$ has degree at most $4+7$ per leg after chord substitution, and the final chord price has at most $4+5+7$. Both checks cover the full closed boxes by exact Bernstein subdivision.

~~~sh
set -eo pipefail
python -IB direct.py | diff -u direct.log -
python -ISB interpolate.py | diff -u interpolate.log -
python -ISB rates.py | diff -u rates.log -
~~~

[First log](direct.log) · [Second log](interpolate.log). Both checks were run internally. The result is a research draft. A general density bound at Barnes–Wall still requires controlling the signed charges together with the modular tail.
