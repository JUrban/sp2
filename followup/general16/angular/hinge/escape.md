# A short test that separates both directional models

[Models and preceding tests](../atoms/planes/README.md) · [Exact check](escape.py) · [Output](escape.log)

Let $Z$ be unit vectors in $\mathbb R^{16}$ with mutual products at most $1/2$. Fix distinct $x,y\in Z$ with $x\cdot y\le -0.2497$. Put $a=0.4997$, $b=0.29$. Among the other vectors write

* $m$ for the number with products at least $a$ with both $x,y$,
* $n$ for the number with product at least $a$ with $x$ and product in $[b,a)$ with $y$.

Then
$$
                  n\le 66(3-m).
$$
Averaging this **linear** inequality needs only triple counts on $Z$. On ordered pairs in the band $|x\cdot y+1/4|\le0.0003$, the formal [6910](../atoms/planes/full.json) and [6942](../atoms/planes/fail.json) data exceed the allowed value of $n$ by factors greater than 1.68 and 5.67 respectively. Both pass every direction and every degree of the earlier plane tests. This separation is robust to small perturbations of products staying in the indicated bands. Further optimization with the new test is needed to assess its effect on a numerical bound.

## Proof

Write $t=-0.2497$. If $x=-y$ both counts are zero. Otherwise take $e=(x+y)/|x+y|$. The sum $L$ of any three common neighbours counted by $m$ has norm squared at most six and height at least
$$
                    h=3a\sqrt{2/(1+t)}
$$
along $e$. Any other vector $w$ counted in either group has height at least $d=(a+b)/\sqrt{2(1+t)}$. Consequently
$$
  L\cdot w\ge hd-\sqrt{(6-h^2)(1-d^2)}>3/2.
$$
For the strict sign, $hd-3/2$ is positive and its square exceeds $(6-h^2)(1-d^2)$. This contradicts the three individual product bounds. Thus $m\le3$ and $m=3$ excludes all the other vectors in both groups.

It remains to show $n\le66$. Set $r=x\cdot y$ and take the vector $v$ in their plane with products $a,b$ with $x,y$ in that order. Its coefficients $(a-rb,b-ra)/(1-r^2)$ are positive. Each of the $n$ vectors has height at least $|v|$ along $v/|v|$. Moreover
$$
 |v|^2=\frac{a^2-2rab+b^2}{1-r^2}
 \ge \frac{a^2-2tab+b^2}{1-t^2}\ge\frac{19}{44}.
$$
With at least two such vectors none can be on the axis. After projection perpendicular to the axis and normalization, the resulting unit vectors in dimension fifteen have products at most $3/25$. Indeed $(1/2-uv)/\sqrt{(1-u^2)(1-v^2)}$ decreases in either height for $u,v\ge\sqrt{19/44}$.

Now $F(s)=(s-3/25)(s+2/5)^2$ is nonpositive up to $3/25$. It has positive monomial coefficients except for its constant term. On summing over **all** ordered pairs of projected vectors, the first and third powers have nonnegative sums by tensor squares. The second power has sum at least $n^2/15$ by the trace inequality. Hence
$$
 n F(1)\ge n^2\left(-\frac{12}{625}+\frac{17}{25\cdot 15}\right)
              = \frac{n^2 F(1)}{66}.
$$
This proves the claim. All comparisons and the two evaluations can be checked with `python -ISB escape.py` beside this file.
