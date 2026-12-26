# Numerical details for the independent checks

Use [the notation of the audit](README.md) with squared radii. All charges in the independent code are in millionths. The level $p$ in density formulas is a fraction. The arithmetic uses exact integers and python-flint rationals. A lower square root is $\lfloor10^{16}\sqrt{x}\rfloor/10^{16}$ by integer square root, and an upper root adds $10^{-16}$. For $\pi$ use $\pi/4=\arctan(1/2)+\arctan(1/3)$ and alternating sums. For other positive arctangents take the reciprocal if needed and halve the angle twice using $u\mapsto u/(1+\sqrt{1+u^2})$. This is increasing. Rounding the denominator up on the lower side and down on the upper side preserves the enclosure. The reduced argument is checked below $1/5$, where eight and nine alternating terms suffice for the required comparisons.

## Conditional transfers

For a simplex of dimension $n$ and squared radius $q<2$, let $c$ be the squared radius after omitting a site of barycentric weight $\lambda$. The normalized weights of the others give variance $q(1-\lambda^2/(1-\lambda)^2)$, bounded above by $c$. The chord proof in [transfers.md](../a05/transfers.md) is valid because $x^3/(1-x)^2$ is convex and the chord extends nonpositively past the crossing. It gives the conditional mean excess of $c$ above $a_{n-1}$ at least
$$
 T_n(q)=L_n(q)(q-a_n),\qquad
 L_n(q)=(n+1)(2/q-1)(1-\sqrt{1-a_{n-1}/q}).
$$
The simplified form makes monotonicity of $L_n$ immediate. To see the concavity of $T_n$, write it as a positive multiple of $(2-q)(s-1/n^2)(1-\sqrt s)$ for $s=1-a_{n-1}/q$. The last two factors together give an increasing concave function on $[1/n^2,1/n]$, since the derivative $1-3\sqrt s/2+1/(2n^2\sqrt s)$ decreases and is positive at $1/n$. The substitution for $s$ is increasing concave. Multiplication by the decreasing affine factor preserves concavity because the cross term in the second derivative is nonpositive.

The variance inequality also gives
$$
 W_n(q,c)=\frac{\sqrt{q/(q-c)}-n}{n+1}
 \ \ge\ \frac{1}{(n+1)\lambda}-1 .
$$
The right side has zero mean at this stage because omission probabilities equal the barycentric weights. Therefore $W_n$ has nonnegative conditional mean. On $x\le q\le y$, $c\le r$, a lower bound for $\sqrt{(q-c)/q}$ is
$$
 \max\{\sqrt{(1-r/x)_+},(2-y)/y\},
$$
where the second term follows from $c\le U(q)=4-4/q$. This gives the rational upper bounds on $W_n$.

For dimensions five and six I verified the [fourth radius lemma](../a19/fourth.md), including the improved multiplier. At fixed earlier simplex coordinates integration in the last one leaves the varying factor $H(v)=1-(1-\alpha/(1-v))^{3/2}$. Its derivative is increasing then decreasing, since the sign of its second derivative is the sign of $4(1-v)-5\alpha$. The minimum secant slope from zero is thus the lesser of the derivative at zero and the full interval slope. The latter is $\sqrt{1-\alpha}$ and dominates $H'(0)$ for $\alpha\le23/40$. Dividing by $H(0)$ gives $3(1-1/(1+s+s^2))/2$ with $s=\sqrt{1-\alpha}$. A lower bound for $s$ is $\sqrt{(R-d_0)/(y-d_0)}$. The remaining clipping and successive omission factors in $J_4(y)$ follow by $d\le U(b)\le U(U(U(y)))$. Conditional on $c$, both $1+J_4(y)(b-b_0)$ and $f(b,c,q)$ are increasing in $b$, so averaging their product gives at least the product of means. Jensen applies to the actual comparator $f$ before any rounding.

## Independent integration

With ordered barycentric tail sums $T_i$, the squared norm is bounded below by the sum of squared pivot radii times $T_i^2-T_{i+1}^2$, by the segment-minimum inequality $p_i\cdot p_j\ge |p_i|^2$ for $i\le j$. Replacing any squared radius by a smaller one preserves this. The ordered sums have constant density $n!$. I used three specializations of the substitution in [the flag proof](../../flags/README.md).

* For the strip in dimensions five and six put $m=n-1$ and $W=c+(q-c)t^2$, $0\le t\le1$. The preceding squared radii are $a_0,\ldots,a_{n-3},b$, taking $b\le R$ by clipping if necessary.
* For the triangle in dimensions five and six use $m=n-2$ with $W=b+(c-b)t^2+(q-c)u^2$ and $0\le u\le t\le1$. The preceding entries are the regular minima.
* For dimension seven put $m=4$, $W=s+(b-s)t^2+(c-b)u^2+(q-c)v^2$, $0\le v\le u\le t\le1$. Again all preceding entries are regular minima.

For $W>R$ write $p_i=(W-R)/(W-A_{i-1})$ for these preceding entries $A_{i-1}$. Let $Z_i=\sum_{j\le i}p_j z_j$. Substitution of the final $n-m$ tail ratios followed by $T_{i-1}^2-T_i^2=p_i z_i$ gives the kernel
$$
 \frac{n!}{2^m}\prod_i p_i
 \int_{z_j\ge0,\ \sum z_j\le1}
 (1-Z_m)^{(n-m-1)/2}\prod_{i<m}(1-Z_i)^{-1/2}\,dz.
$$
It is zero at $W\le R$. In the strip the exponent is zero, so factor out $p_m$ and tabulate everything else. In the triangle replace the exponent $1/2$ by $1$ to get a lower bound. In seven dimensions it is already $1$.

Here is the arithmetic behind [sample](kernel.py). Expand the inverse-root product starting at its last variable. For powers $\alpha_j$ of $p_j z_j$, the coefficient times $\prod\alpha_j!$ is
$$
 \prod_{j=1}^{m-1}
 \prod_{r=0}^{\alpha_j-1}
 \left(\frac{m-j}{2}+\sum_{l>j}\alpha_l+r\right).
$$
Indeed, the factors already expanded in larger indices add their powers to the exponent of the remaining inverse factor. At total degree $k$ use denominator $(m+k)!$ by simplex integration. A factor $1-Z_m$ then multiplies the term by
$$
 1-\frac{\sum_{i=1}^{m}(\alpha_i+1)p_i}{m+k+1},
 \qquad \alpha_m=0 .
$$
During the descending recurrence the code stores sums with scale $(2d)^k$ for a common denominator $d$ and a second sum marked by $d\sum(\alpha_i+1)p_i$. All omitted terms of degree above 16 contribute nonnegatively, since $1-Z_m\ge0$. This computation is independent of the Catalan and exponential-moment routines in the original checks.

The grid spacings are $1/5000$ in dimensions five and six and $1/3000$ in dimension seven. For interpolation consider the exact tabulated integrand before truncation, including its prefactors. Write $x=W-R$, with dot denoting $x\,d/dx$. Each $e_i=-\dot{\log(1-Z_i)}$ is the mean of $p_j$ under weights $z_j(1-p_j)$ up to $i$ and unused mass at zero, after normalization. Thus $0\le e_i\le p_i$ and $|\dot e_i|\le1/4$ by $\dot e_i=\mathbb E[p(1-p)]-\operatorname{Var}(p)$. Its logarithmic derivative $S$ for the strip table is $\sum_{i<m}(1-p_i+e_i/2)$. In the other two tables add $1-p_m-e_m$. The code verifies the needed lower sum of $1-p_i$ at the upper end of each grid. Consequently $0\le S\le4$ and $\dot S\le5/8$. Thus for the table's exact kernel $K$ one has $0\le K'\le4K/x$ and $K''\le13K/x^2$. On a mesh interval with $x$ starting at $g$ mesh widths above the crop, $g\ge1$, the maximum of $K$ is at most $(1+1/g)^4$ times its value at any point in that interval. The error of linear interpolation from above is at most the squared width times $\sup K''/8$. Divide the sample at the right endpoint by $1+13(g+1)^4/(8g^6)$ and round down to the $10^{-20}$ grid. The correction at the left endpoint is at least as large in relative terms. The first interval above the crop uses zero.

In dimensions five and six Jensen is applied to the **true** kernel before the triangle replacement or strip factorization. For the triangle the logarithmic derivative is at least $s=\sum_{i\le m}(1-p_i)-1/2$, and the derivative of this logarithmic derivative is at least $-3m/8$. The program checks $s>1$ and $s(s-1)>3m/8$. For the full strip the corresponding bounds are $S>2$ and $\dot S\ge-7/4$. The zero extensions remain convex since the kernels vanish with order at least two at the crop. This also handles a clipped strip entry $b=R$ with $p_m=1$ above the crop.

The strip rounds $b,c,q$ down at spacing $10^{-11}$. For $c<R$ begin at a rational lower bound on $\sqrt{(R-c)/(q-c)}$, omitting only zero integrand. Divide the remaining interval into 48 pieces and use the exact mean square $(u^2+uv+v^2)/3$ on each $[u,v]$. The triangle and tetrahedron round their radii down at spacing $10^{-10}$. For $k$ ordered coordinates in bin $i$ of a mesh of width $1/D$, the $j$th smallest has mean square
$$
 \frac1{D^2}\left(i^2+\frac{2ij}{k+1}
                  +\frac{j(j+1)}{(k+1)(k+2)}\right).
$$
I use $D=8$ on the triangle and $D=16$ in the first short range or $D=11$ elsewhere on the tetrahedron. The code uses the corresponding multinomial counts for equal bins, then divides by the factorial of the number of ordered coordinates. In dimension seven the corrected table itself passes the nonnegative, increasing and discrete convexity tests. Its interpolant averaged at the mesh means is therefore jointly convex and increasing as a function of its four real arguments, prior to rounding. These monotonicity statements hold on the entire product of the comparison intervals because the coefficients of $W$ are nonnegative and sum to one.

## Interval coverage

For the five- and six-dimensional angular cost I subdivide the edge excess into 160 bins. A tangent at an approximate maximum of $\Phi$ gives an upper bound by taking its larger endpoint value on $[0,h^2(b_*-b_0)]$. For the edge ratio the function to minimize has the form
$$
 c/m+a m+b+\kappa(gm-t_x)_+ .
$$
Its unconstrained minimizer is the median of $\sqrt{c/(a+\kappa g)}$, $t_x/g$ and $\sqrt{c/a}$. Clip this to the allowed interval for $m$. Rounding the two roots down gives a lower location within $10^{-16}$ of the minimizer, so add that width to the denominator only in the decreasing term. This gives the independent lower bound on the ratio.

For short vertices in those dimensions I use $c$ directly instead of partitioning the probability $\lambda$. On each interval $[x,y]$ in $q$, partition $[c_0,U(y)]$ into $[l,r]$. Set $B=\min(T_{n-1}(l),T_{n-1}(r))$ using lower root-adjusted coefficients. Concavity gives this lower bound for the mean excess of $b$. With $C$ the upper cost from the angular calculation I check for one common $g\ge0$
$$
 (1+J_4(y)B)\,f(b_0+B,l,x)\ge p_{\rm millionths}+C+g\,w_n(x,y,r),
$$
where $w_n$ is the upper bound for $W_n$. A positive or negative $w_n$ gives an upper or lower constraint on $g$ respectively. Refine the obstructing intervals and check the final slope on the complete cover. If this fails, bisect $[x,y]$. The other acceptance case is a nonpositive target at $g=0$.

For the long tests the harmonic term $MN/(4N+5M)$ is at most $(4z^2M+5N)/(4z+5)^2$ for every $z\ge0$ by completing the square. The code tries several $z$ and bounds each affine expression by its endpoint maximum. It uses $\arctan(Z/\sqrt{1-Z^2})$ for the arcsine. At $H\le q<J$ the unweighted nontransition case beyond $U(H)$ uses the uniform exterior bound and $\lambda\ge1-J/2$. For the other cases it bounds the ordinary required amount by $p_{\rm millionths}+P_L w_n(H,H,r)$ using the square-root term only, or by $p_{\rm millionths}$ for the tail. The comparison for $q\ge J$ away from transitions uses regular minima and $J$. No assumption of simplicity is made for that tail.

In seven dimensions the first short range uses a common nonnegative multiple of $W_7$ on each $q$ interval, with the successive conditional transfers for $b$ and $s$. For $I\le q<J$ the two bounds $B_1,B_2$ in [the proof](../a05/README.md) hold for the same mean conditional on the first two omissions. The second follows by taking the minimum of $f(s,b,c,q)-6720W_5(b,s)$ and then using the nonnegative conditional mean of $W_5$. Thus their maximum is valid before averaging over the first two omissions. In particular switching tests between boxes is legitimate. In the long range $2-q$ is fixed at the vertex and positive. Multiplying both reciprocal terms by it preserves the mean sign. The independent program used the third omission test in 71 successful boxes with $h(b)=0$, covering all $s$ on each such box.

All transition boxes in the independent programs use $j\le U(r)$ and $l\ge4/(4-i)$ for $b\in[i,j]$ and $c\in[l,r]$. The lower bound on $c-b$ is $\max(l-j,(2-r)^2/r)$ since $c-U(c)$ decreases. At the long end both weight and angle increase with $q$. The two upper bounds on short incidence angles follow from this same gap on the transition edge and the monotone decrease of $4/(4-b)-b$ on the other edge. The resulting bound on the short surplus is a **lower** bound. For $q\ge J$ a transition has $c\le U(H)$ by its short endpoint. For ordinary incidences in that range the verifier uses only the regular minima and $J$. All boxes unresolved at an acceptance threshold are subdivided or cause failure. The original codes use different partitions, moment orders and angular enclosures. I checked the signs of their rounding and the paths on which unsuccessful subdivisions are retried.

## External inputs and unrestricted density

I used Li's recorded pointwise cap losses from [5D](../../flags/external/5/endpoint.log) and [6D](../../flags/external/6/endpoint.log), checking their squared crop radii. For unit-ball volume $V_n$ and cap loss $L$ the exact bound is
$$
 \Delta_n\le \frac{1-p}{R^{n/2}-L/V_n}.
$$
The program evaluates it with a lower bound on $V_n$. This avoids rounding the local density first. The exact products in [Astra 19's proof](../a19/README.md) using the rounded local densities also pass.

For dimension seven I use the [assembly constants recorded by Astra 29](../a29/README.md#conversion-to-density), relying on that external input. The triangle cancellation and Poisson summation apply to the sum of cropped volumes over a period. The new exterior estimate enters only after that sum. Put $D=\rho V$ for volume fraction and $V=16\pi^3/105$. With $L=\binom{2000}3(R-1-4/(12-2.355^2))^5/2$ the resulting inequality is
$$
 D\left(R^{7/2}-\frac{10.6613798993+L+2435455380809/125000000000000}{V}\right)
 +D^2\frac{(4\pi/7)^{7/2}}{V^2}\frac{16803837047543}{200000000000000}
 \le1-p .
$$
Rounding the two coefficients down gives a positive increasing quadratic. The value at $D=0.316173758568578$ exceeds the right side by at least $2859/10^{18}$. Using only the reference bound and quadratic coefficient of [the original proof](../../flags/README.md#converting-to-density) instead gives the strict endpoint $0.316173758824605$. Both imply the stated $0.316173759$. I did not repeat the large external local and Fourier certificates. The repository includes their [earlier replay](../../flags/external/7/replay.log).

For completeness a cube of side $b>2$ can be repeated at period $b+2$ and saturated on the torus. Thus every such cube's centre count satisfies the periodic bound with relative factor $(1+2/b)^n$. To compare ball windows cover the centres whose balls meet them by those cubes. The union of the cubes lies in the enlarged ball with radius increased by $1+\sqrt n b$. First let the radius tend to infinity and then $b$ tend to infinity. The same uniform root bounds the unrestricted supremum, so the positive gaps to the rounded endpoints survive.
