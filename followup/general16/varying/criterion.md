# Letting the width vary with the opposite edge

Take $T\ge8/5$ and any parameters
\[
  0<a\le.009,\qquad a\le e\le .04 .
\]
Normalize distances so the separation of centers is at least one. Fix an edge of squared length $d\ge T$. Put $D=d/2-1$ and define
\[
  E=a+(e-a)\min\{1,\max(0,(|D|-.01)/.04)\}.
\]
In the [unrestricted criterion](../../solo16/universal/criterion.md), the following share is valid in place of the previous rule. For each third center with squared distances $r_i,s_i$ to the endpoints put $v_i=r_i+s_i-2$ and take
\[
   B_i=A(1-v_i/E)_+ .
\]
Here $A$ is the maximum of the following quantities, clipped at one.
\[
 \begin{split}
 &0,\quad D,\quad \min\{1/16,\ D/(8a)-3/160\},\\
 &\min\{1/n,\ p+p(D-p)/e\}\quad(1\le n\le15,\ p=1/(n+1)),\\
 &A_b=\frac{2b/15+D((1-2b)/15+b^2)}{(1+b)^2},
       \quad b=.33,.4,.5,.6,.75,1,1.25,1.5 .
 \end{split}
\]
The rule is continuous in all three squared distances. In particular every third center for the same edge sees the same multiplier $A$ and the same width $E$.

## Count estimates

Keep only $v_i<E$. Write $m$ for the count, $w_i=1-v_i/E$ and $W=\sum w_i$. We prove $AW\le1$. Assume $m\ge2$ and $A>0$. By the [midpoint identity](../../solo16/universal/criterion.md) the displacements $x_i$ from the midpoint satisfy $2|x_i|^2=1-D+v_i$, hence the mean of the $v_i$ is at least $D-1/m$ by summing squared distances. Thus $\sum_i(D-v_i)\le1$. When $D\ge E$, the candidate $D$ works by $D w_i\le D-v_i$. When $D<E\le.04$ this candidate is dominated by $A_1=1/30+7D/30$.

For an integer candidate, $D\le p$ gives $p+p(D-p)/e\le D$ since $p>e$. For $D>p$ the width is $e$, and the cap suffices if $m\le n$. Otherwise set $y=1/m\le p$. We have
\[
   W\le m(1-(D-y)/e),\qquad
   \frac1W\ge \frac{y}{1-(D-y)/e}\ge\frac{p}{1-(D-p)/e}
      \ge p+p(D-p)/e .
\]
The middle inequality holds because the denominator is positive and the function of $y$ decreases for $D>e$.

## Near a right angle

Consider $0<D\le.01$, where $E=a$. Project the $x_i$ perpendicular to the edge and multiply by $\sqrt2$, as in the [affine dependence lemma](../rank/criterion.md). The resulting vectors in dimension fifteen have squared norms between $l=.9899$ and $h=1.009$ and pairwise products bounded by
\[
 \min\{\eta,\ (v_i+v_j)/2-D+a^2/4\}, \qquad\eta=.0091.
\]
At normalized cosine cutoff $c=\eta/l$, the quadratic spherical bound $30(1-c)/(1-15c)$ gives $m\le35$. Hence $\kappa=1-l/(2h+2(m-1)\eta)<.64$.

In this application the **first** power of $v_i$ is useful. Suppose $m>16$ and $D/(8a)-3/160>0$. Let $P$ be the projector onto the affine dependencies. The inequality before Cauchy in the [lemma](../rank/criterion.md) and $v_i\ge0$ give
\[
 \sqrt\kappa\sum_i v_i\ge\sum_i\sqrt{P_{ii}}v_i
 \ge (D-a^2/4)\sum_i\sqrt{P_{ii}}
 \ge (D-a^2/4)(m-16)/\sqrt\kappa .
\]
Writing $t=D/a$ gives
\[
   W\le\max\{16,35-19(t-.005)/.64\}.
\]
At $t\ge .65$ the right side equals 16. For $.15\le t\le.65$,
\[
   (t/8-3/160)(35-19(t-.005)/.64)\le1
\]
since this quadratic increases up to $.65$ and its value there is below one. This proves the claimed option when $D\le .01$.

For $D\ge .01$ we have $D>E+E^2$. On $[.01,.05]$ the difference is concave and both endpoints work. Beyond that interval the width is constant. Thus the projected vectors have strictly negative pairwise products and $m\le16$ as in the [obtuse angle test](../obtuse/criterion.md).

## The spherical options

For $D\ge 1/10$ the candidate $D$ dominates every $A_b$, by comparing values there and slopes. Otherwise put $g=1-D\in[.9,1.2]$ and $t_0=1-1/g$. The [projection calculation with the individual radii](../../solo16/universal/criterion.md) gives, with $s=(v_i+v_j)/2$,
\[
 t_{ij}\le\frac{g-1+s+s^2/d}{\sqrt{(g+v_i)(g+v_j)}}
 \le t_0+\frac{1.14s}{g}\le.205.
\]
Indeed the projected squared radii are at most $.62$ and projected squared separation is at least $1-.04^2/1.6$. This justifies monotonicity and nonzero radii. The middle inequality uses $10/9+.04/1.6<1.14$ and the last bound follows by maximizing $1-(1-1.14s)/g$.

Apply the addition theorem to $F(t)=g(t-t_0)(t+b)^2/(1+b)^2$ in dimension fifteen. Its constant coefficient is $A_b$ and its higher coefficients are nonnegative since $2b\ge t_0$ and $3/17+b^2-2bt_0>0$. We have $F(1)=1$ and $F(t_{ij})\le c_b s$ with $c_b=1.14((b+.205)/(1+b))^2$. Whenever $A_b$ is a maximizing option, $A_b>.04c_b$. This follows by comparing $A_b$ with the preceding entry, using $D\ge-.2$ for the first one. See the [fraction checks](check.py).

Put $V=\sum_i w_i v_i$. The linear taper gives an identity on the diagonal, so
\[
  A_b W^2\le\sum_i w_i^2+c_b W V
         =W-V/E+c_b W V .
\]
Use $c_b\le A_b/E$ and suppose $A_bW>1$. This gives
\[
    W(A_bW-1)\le(A_bW-1)V/E,
\]
contradicting $V<EW$. Thus the linear taper works without a loss at $v_i=0$.
