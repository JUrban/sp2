# A direct seven-dimensional exterior estimate

For the squared crop radius $R=81/50$ the global exterior fraction is at least **0.000313**. With the local input and notation of [the three-radius argument](README.md) this gives
$$
 \delta_7<0.316363789524426.
$$
This strengthens §5 of that argument and replaces the reference quadrature and gradient comparison. It still uses the [two-face area lemma](https://github.com/janahesse580-star/sphere-packing-7d/blob/cdcbd96729f96af0f2a95ff294624ad380a4825d/paper/flags.tex) and [local assembly](https://github.com/janahesse580-star/sphere-packing-7d/blob/cdcbd96729f96af0f2a95ff294624ad380a4825d/paper/assembly.tex). The code below proves the exterior improvement. The cited local cropped-volume proof is an external input.

## Averaging the actual radii at each vertex

Here $b_0=5/3$, $c_0=12/7$, $a=7/4$, $Q=37/21$, $H=9/5$, $H'=229/125$. Write $p=313/10^6$ and $\mu=11/2000$. The area lemma states that the volume-weighted mean of
$$
 \ell=\begin{cases}
 q-Q+(c-c_0)/2 & q<H,\\
 H-Q & q\ge H
 \end{cases}
$$
is nonnegative. It suffices to show that at each vertex the average exterior fraction is at least $p+\mu\,\mathbb E_v\ell$.

Use §§1–3 of the three-radius proof. For a threshold $h$ let $k_b(h), k_c(h)$ be the two transfers, with $e$ the least positive multiple of $1/1000$ with $M\ge h$ in §2. We apply them also for $q=h$ when $h<2$, since all their inequalities then remain valid. For $a\le q<H$, use 50 intervals of length $1/1000$ starting at $a$, taking $h$ to be the right endpoint of the interval containing $q$. Put $z=\mathbb E_v c$. Jensen and monotonicity bound the mean exterior fraction from below by
$$
 f(b_0+k_b(h)(q-a),z,q),\qquad
 c_0+k_c(h)(q-a)\le z\le4-4/q .
$$
The upper bound follows from the radius recursion. The exact subdivision in [seven.py](seven.py) proves the displayed lower bound is at least $p+\mu(q-Q+(z-c_0)/2)$ on this whole region. It uses lower box endpoints in $f$ and upper endpoints in the affine comparison, reducing the allowed $z$ interval by the two inequalities above. For $H\le q<H'$ apply the transfers at $H'$ and evaluate their lower bounds at $H$. For $q\ge H'$ truncate at $(b_0,c_0,H')$. Both resulting exterior fractions are at least $p+\mu(H-Q)$.

Summing proves the exterior estimate. In §5's final density conversion take $g=p-0.0002805474856$ and $h=g/1.01$. The number subtracted here enters only through the previously certified lower bound on the assembly quadratic at $U/V$.

## Lower bounds for the integral

The following explains [kernel7.py](kernel7.py). It uses the exponential-moment recurrence from the [seven-dimensional exterior calculation](https://github.com/janahesse580-star/sphere-packing-7d/blob/cdcbd96729f96af0f2a95ff294624ad380a4825d/paper/exterior.tex), with a positive truncation, interpolation by convexity estimates, and integration over small triangles.

**Univariate samples.** In §3 of [the three-radius proof](README.md), take $m=5$. The nonconstant part of the integrand after removing $\prod_i p_i$ is
$$
 (1-Z_5)\prod_{i=1}^5(1-Z_i)^{-1/2}.
$$
Retain the homogeneous terms of the product through total degree 25 in $v$, multiplying by the exact $1-Z_5$. Every discarded term of the product is nonnegative, so this is a lower bound. Let $A_k$ be its degree-$k$ term before that multiplication. For a common denominator $d$ of the $p_i$, the array after processing variable $i$ stores
$$
 M_{k,j}=\mathbb E[(4d)^k A_{i,k}(d Z_i)^j],\qquad k\le25,\quad k+j\le26
$$
on independent mean-one exponentials, with $A_{i,k}$ using just the first $i$ inverse roots. Start with $M_{0,0}=1$ and zeros elsewhere. Adding the next variable to $Z$ gives the ascending update $M_{k,j}\gets M_{k,j}+j(dp_i) M_{k,j-1}$ by the binomial theorem and factorial moments. Inserting its inverse root gives the descending degree update $M_{k,j}\gets M_{k,j}+\sum_{l=1}^k {2l\choose l}M_{k-l,j+l}$. A monomial of degree $k$ integrates over the simplex to its exponential moment divided by $(5+k)!$ by repeated beta integration. Thus a lower sample of $K$ is
$$
 \frac{315}{2}\prod_i p_i
 \sum_{k=0}^{25}\frac{(6+k)d M_{k,0}-M_{k,1}}{(4d)^k d(6+k)!}.
$$

**Between samples.** Sample $K$ at spacing $\eta=1/2000$, rounding down to multiples of $10^{-14}$. On an interval starting at $R+x$, §3 implies
$$
 K'\le5K/x,\qquad K''\le(165/8)K/x^2.
$$
Here the first inequality uses the local denominator $W-R\ge x$ and the second uses $S\le5$, $\dot S\le5/8$. Thus the maximum of $K$ is at most $(1+\eta/x)^5$ times its value at any point in the interval by integrating the logarithmic derivative. The linear interpolant of exact samples exceeds $K$ by at most $\eta^2\sup K''/8$ by the second derivative remainder. It follows that dividing both lower samples by
$$
 1+\frac{165}{64}(\eta/x)^2(1+\eta/x)^5
$$
and rounding down again gives a linear interpolant bounded above by $K$. All sampled intervals are inside the range of convexity verified by **minimum_slope** at $H'$.

**Integrating the two remaining variables.** Split $0\le u\le t\le1$ into $20^2$ congruent triangles using the square mesh with diagonals parallel to $u=t$. Jensen bounds the integral on each by its area times $K$ at the mean of $W=b+(c-b)t^2+(q-c)u^2$. The mean of either coordinate squared, for its three values $(i,i,i+s)/20$ with $s=\pm1$, is $(6i^2+4is+1)/(6\cdot20^2)$. This follows immediately from uniform barycentric coordinates. The code evaluates the lower interpolant at these rational means. The outer subdivision and final density comparison use rational arithmetic throughout.
