# Why the height kernels have the required sign

At separation $\sqrt2$, use $d=14,15$ horizontal coordinates. Put $D_d=\{x\in\mathbb Z^d:\sum x_i\in2\mathbb Z\}$. Write $y_i=\cos^2(\pi x_i)$ and
$$
 R_{14}=\sum_i y_i,\qquad
 R_{15}=\sum_i y_i-\frac{\sum_i y_i^2}{\sum_i y_i}
$$
using zero if the denominator is zero. Then
$$
 h^2+\operatorname{dist}(x,D_d)^2\ge 2
 \quad\Longrightarrow\quad
 (7-4h^2)R_d\le42. \tag{1}
$$
Equality is possible only for half-integral $x$ and $2h$ integral.

## Reduction to one scalar loss

Write
$$
 u_i=4\,\operatorname{dist}(x_i,\mathbb Z)^2,\quad
 m=\max\sqrt{u_i},\quad Q=\sum u_i,\quad E=\sum u_i(1-u_i),\quad w=1-m .
$$
Rounding to the nearest integer vector and, if necessary, changing the coordinate of largest error to the next integer gives $4\operatorname{dist}(x,D_d)^2\le Q+4w$. Thus $7-4h^2\le Q-1+4w$.

We may assume $(7-4h^2)R_d\ge42$ and hence $R_d\ge6$. For $d=14$ append a zero to the list of $u_i$ and a one to the list of $y_i$. This can only increase the quantity to be bounded, since $R_{15}(y,1)-R_{14}(y)=\sum y_i(1-y_i)/(1+\sum y_i)\ge0$. Next, $R_{15}$ is increasing in each entry. With all others fixed and summing to $b$, its derivative is $(b^2+\sum_{j\ne i}y_j^2)/(b+y_i)^2$. We can therefore replace each $y_i$ by $(1-u_i)^2$. Indeed $\sin(\pi a/4)\ge a/\sqrt2$ on $[0,1]$ by concavity, so $\cos(\pi a/2)\le1-a^2$, strictly inside. If any $u_i$ is fractional, the increase is strict since there are several positive entries.

Write $Y=\sum(1-u_i)^2\ge6$. We obtain
$$
 R_d\le 14-Q-E+\frac{\sum (1-u_i)^2u_i(2-u_i)}Y
 \le 14-Q-\tfrac23E .
$$
In particular $Q\le8$. It remains to show
$$
 (Q-1+4w)(14-Q-\tfrac23 E)\le42. \tag{2}
$$

## The scalar inequality

We have $E\ge(1+m)wQ$ and $E\ge\{Q\}(1-\{Q\})$, with braces denoting fractional part. The latter follows by pushing two fractional entries apart with fixed sum until one is integral and iterating.

* **$6\le Q\le8$.** Here $m\ge\sqrt{6/15}>3/5$, so
$$
 \tfrac23(Q-1)E\ \ge\ 32 w\ \ge\ 4(14-Q)w .
$$
Thus the left side in (2) is at most $(Q-1)(14-Q)$, which suffices up to $Q=7$. For $7\le Q\le8$ we can reserve $(Q-1)E/6\ge(Q-7)(8-Q)$ since $(Q-1)E/2\ge 6(1+3/5)\,7w/2\ge4(14-Q)w$. This pays for exactly the possible excess of $(Q-1)(14-Q)$ over $42$.
* **$Q\le6$ and $m\ge1/2$.** We have $\tfrac23 E\ge w Q$. Bound the left side by $(Q-1+4w)(14-(1+w)Q)$. For $w\le1/8$ this increases up to $Q=6$, where it equals $40+2w-24w^2<42$. On $1/8\le w\le1/2$ its unrestricted maximum over $Q$ is
$$
 \frac{(13+3w+4w^2)^2}{4(1+w)}<42 .
$$
Indeed, the numerator minus $168(1+w)$ is convex and negative at both endpoints.
* **$m\le1/2$.** Here $\tfrac23 E\ge Q/2$. Set $a=\sqrt{Q/15}\le m$. The product is at most $(15a^2+3-4a)(14-45a^2/2)$. Subtracting this from $42$ gives
$$
 a\left(\frac{71}{16}+\frac{165}8(a-1/2)
          +\frac{675a+495}2(a-1/2)^2\right)\ge0,
$$
as is seen by replacing the quadratic coefficient by $247$.

Finally equality forces integral $u_i$ by strictness above. If $Q=0$ it forces $4h^2=4$, and otherwise $(Q-1)(14-Q)=42$ forces $Q=7,8$ and $4h^2=8-Q$. This proves (1) with its stated equality restriction.
