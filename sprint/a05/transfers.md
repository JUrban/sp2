# A uniform transfer between successive squared radii

Use a Delaunay simplex or one of its subsimplices of dimension $n\ge2$ in the [short-vertex setting](../../flags/README.md) with squared circumradius $a_n=2n/(n+1)\le q<2$. Write $a_{n-1}=2(n-1)/n$, and $c_i$ for the squared radius of the facet omitting site $i$. In the flag-volume average, the probability of choosing this facet is its opposite circumcentre barycentric coordinate $\lambda_i$. The same rule holds conditionally at later omissions.

**Claim.** With $r=\sqrt{1-a_{n-1}/q}$ and $\tau=2/q-1$,
$$
 \sum_i\lambda_i(c_i-a_{n-1})\ \ge\ L_n(q)(q-a_n),\qquad
 L_n(q)=(n^2-1)\tau\frac{r+\tau}{nr+1}.
$$
The coefficient decreases with $q$ and satisfies $L_n(a_n)=1-1/n^2$.

Indeed $\lambda_i\ge t=1-q/2$ by separation. The weighted mean of the other sites with normalized weights lies at squared distance $q\lambda_i^2/(1-\lambda_i)^2$ from the circumcentre. Its variance is $q$ minus this quantity, and the facet squared circumradius is at least this variance. Also $c_i\ge a_{n-1}$ by separation. Therefore
$$
 \lambda_i(c_i-a_{n-1})\ge q\lambda_i
 \left(r^2-\frac{\lambda_i^2}{(1-\lambda_i)^2}\right)_+ .
$$
For $q>a_n$ set $u=r/(1+r)>t$. Before taking the positive part the right side is concave in $\lambda_i$ since $z^3/(1-z)^2$ is convex. On $[t,u]$ take the chord ending at zero, and extend that same line past $u$, where it is nonpositive. Summing at the actual $\lambda_i$ gives the lower bound
$$
 \frac{(n+1)u-1}{u-t}\,tq(r^2-\tau^2)
 =q\tau(nr-1)(r+\tau)=L_n(q)(q-a_n).
$$
The last equality uses $q(n^2r^2-1)=(n^2-1)(q-a_n)$. For $q=a_n$ the assertion follows from $c_i\ge a_{n-1}$.

For monotonicity,
$$
 \frac{L_n'}{L_n}\le
 -\frac2{q(2-q)}+\frac{r'}r(1-n\tau).
$$
This drops the negative derivative of $\tau$ inside $r+\tau$, and uses $r'>0$ and $0\le n\tau\le1$. The last term is at most $(n+1)/(2q)$ since $r'/r=a_{n-1}/(2q(q-a_{n-1}))$ and $1-n\tau=(n+1)(q-a_n)/q$. The negative term is at most $-(n+1)/q$. This proves the claim. The formula for $L_n$ is increasing in $r$ at fixed $\tau$, so [transfers.py](transfers.py) rounds each square root down to a multiple of $10^{-9}$.

In dimension seven use $s,b,c,q$ for the last four squared radii and $s_0,b_0,c_0,a$ for their regular minima. Put $U(z)=4-4/z$. For a vertex with $x\le q\le y<2$, all its flags have $c\le U(y)$ and $b\le U(U(y))$ by the adjacent-radius inequality. Applying the claim successively gives
$$
 \mathbb E_v(c-c_0)\ge C=L_7(y)(x-a),\qquad
 \mathbb E_v(b-b_0)\ge B=L_6(U(y))C,\qquad
 \mathbb E_v(s-s_0)\ge S=L_5(U(U(y)))B.
$$
Every step uses the bound conditional on the preceding choices. Lower rounding of any coefficient remains valid. By [the four-radius convex minorant](four.md), the checker can now use the computed exterior lower bound at $(s_0+S,b_0+B,c_0+C,x)$ for the mean exterior fraction at this vertex.
