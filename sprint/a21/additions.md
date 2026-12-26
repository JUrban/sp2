# Audit of follow-up conversion arguments

I find no gap in [the slit conversion](../a14/slit.md) through `b50084f`, or in the endpoint refinements [for the Poisson tilt](../a12/poisson.md) and [for the slit](../a12/slit.md) through `63439e0`. The unit-circle estimate remains an independent input. These notes explain the changes to the [original audit](README.md). [additions.py](additions.py) replays the original checks and independently checks the additional scalar inequalities with fractions.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 17 venv/bin/python sprint/a21/additions.py
```

## Both slit banks

Take $Y\ge Y_0\ge3.7$, $t=e^{-\pi Y}$, $u=-1/2+iY$ and $z=Z(1+u)$. The tangent formula gives $u(z-i)=i(1-2Yt)/(1-it)$. This verifies the unit-circle parametrization and $\Im z/\Re z=x-1/(4x)$ for $x=(Y+t/2)/(1-2Yt)>Y$. The gap estimate on $D$ needs the factor $2/\pi$ with its sign. Indeed the derivative of $\Re D(1+u)+\log|u|$ is $2\pi Yt/(1+t^2)$ and the limit is zero. Integration from infinity gives an upper bound $-(2Y+2/\pi)t/(1+t^2)$. Subtracting $\log|u(z-i)|$ gives
$$
 \frac{\Re D(1+u)-\log|z-i|}{t}
 \le -p+(2Y+p)t^2+t/2+\frac{2Y^2t}{1-2Yt}<-.6361 .
$$
Each positive term decreases with $Y$ in this range.

With $v=\sin(\pi w)$ and $A=\cosh(\pi Y_0)$ the square-root argument lies on the nonpositive real axis exactly on the given cuts. For $r=\sqrt{1-(v/A)^2}$ and $j=(v/A)/(1+r)$, $|j|^2=|1-r|/|1+r|\le1$. The inverse relation gives $\Re(v/A)=2(1+|j|^2)\Re j/|1+j^2|^2$. Thus $\Re U$ is nonpositive on the displaced left, zero on the right, and $c/\cosh(\pi Y)$ on either bank at either sign of the height. This last number is at most $.636t$. On a bank the crossing argument is the conjugate midline point, so (1) applies by conjugation. The linear part of the tilt costs at most $-.001b$ there and the rational part has nonpositive real part. This gives (3) uniformly to infinity. The argument does not require the complex phases of the two banks to agree.

## Displaced edge and saddle margin

For all these $Y_0$ one has $A>54000$, $b=\pi c/(2A^2)<2\cdot10^{-10}$. The formula $U'=2b\cos(\pi w)/(r(1+r))$ gives $|U'|\le1.00001b$ on the real segment and $|U''|\le40b$ up to height one, using $|r-1|\le144/A^2$ and $|r'|\le144\pi/(|r|A^2)$ there. The rational term costs at most $60b^{3/2}$ in the first derivative and $1200b$ in the second, with second derivative at most $b$ on the right half. Therefore $|h'|\le1.01b$ on the real segment and $h'\ge.997b$ on $[-d,0]$.

Since $J_0$ vanishes identically in height, the second normal derivative is the Laplacian there, equal to $|Z'|^2/a_0^2$. With $u_1=1-\pi y/\sinh(\pi y)$, this is $u_1^2/y^2+(1-u_1)^2\le1$ by $0\le u_1\le 2y^2/(1+y^2)$. The upper bound follows from the same series comparison as in the original descent. At heights $y\ge2$ the radius $.4$ circle around $1+t+iy$ gives
$$
 y|Z-i|\le 1.25+1.625\cdot3y e^{-\pi(y-.4)}<2 .
$$
Cauchy's estimates, integration from zero displacement and the compact-range bounds then give the claimed ratios $17,80,626$. In particular $|\partial_t^3 J_t|<15000$ and $J_d\le(2+20000 b)b^2$. Up to height $.3\sqrt b$, horizontal integration from $\Re w=0$ gives $\Re U(-d+iy)\le-2(1-40(d+.3\sqrt b))b^2\le-1.999b^2$. The gap tangent from the original audit is still valid for this larger $b$. With the rational penalty at most $-60by^2$ in this range, the cost is at most $(2.00002-1.999-.508)b^2<-.506 b^2$. Beyond this height the penalty is at most $-5.4b^2$ and $\Re U\le0$, as required.

The stronger unperturbed bound from [the descent lemma](../a12/descent.md) for $|y|\ge1$ is also valid. At $s=1$, height one, the drop is $-\log(pa)-1+pa\ge(1-pa)^2/2>1/18$ with $a=\tanh T$. At $s=1-v$, the change in $D(s)-s$ is nonnegative since $P Z'\le pT$, using $Z''\ge0$ on the real segment from the sign of $\Im Z'$. The cutoff change costs at most $v^2$ by $p-P(1-v)\le Tv^2/2$. Integrating $(P(w)-P(s))Z'(w)$ along the segment $w=r+i$, $s\le r\le1$, costs at most $8v^2$ in the real part since $\Re P(w)\ge P(s)$ and $0\le\Im P(w)\le2(1-r)$. Thus for $v\le1/20$ the drop exceeds $1/18-9/400>1/20000$. Otherwise $v/1000$ suffices.

The perturbation inequalities of that lemma hold on the truncated range. For $s<1/2$ use $(1240+76\cdot1.01)b<.0005$, and for $s\ge1/2$ use $(41+76\cdot1.01)\sqrt b<.003$ since $v\ge3\sqrt b$. The far-height loss is below $1/40000$. Only the derivatives at low height and real-part differences on the segment in question enter the proof. The minimum satisfies
$$
 F(s_0)/b^2 \ge 2\cdot.997-.997^2/2-2\cdot1.00001-120b>-.504 .
$$
For $r_*=3\sqrt b$, the unperturbed endpoint deficit is between $.5r_*^2$ and $.55r_*^2$ and the derivative shift costs at most $1.01b$. Thus $p-r_*^2\le x_*<p$, and $4r_*^3<.0016b$. The right tilt then gives $-.0004b$ for the tail via (30)–(31), strictly below $-.506 b^2$.

## Contour accounting and density

For $H$ and $H/(w-u)$ use both banks of both cuts. At fixed rectangle height and fixed $m$ the integrands are bounded in a neighborhood of each tip off the cuts. Hence shrinking the small cap arcs and passing to the one-sided bank limits is legitimate. Sending the rectangle height to infinity afterward is justified by the same Gaussian domination as in the first audit. On the other hand each individual low-energy integral moves only between heights $-3.5$ and $3.5$. The formula for $D'$ gives $|\Re D'|<.084$ at these and all greater absolute heights. The right edge value is at most $-\log 3.5$, so the horizontal connectors and right tails have $\Re F_x<-1.14$, compared with $F_x(s_x)>-1.01$. This is a uniform exponential margin even after the $m^{1/2}$ prefactor is removed. All derivative comparisons for the shifted Cauchy integrals occur on the compact central rectangle where the tilt is holomorphic. No derivative estimate at a slit tip enters. The residue and endpoint arguments from the first audit apply, with a margin $.002b^2$.

The maximum over $t$ and unit nonnegative weights on a fixed finite set is attained, by uniform decay at both ends. Dilation normalizes this maximum to one. For the maximizing weights the diagonal equals one and Gaussian Fourier inversion gives a positive dual measure by pushing forward $|\sum_i u_i e^{2\pi i X_i\cdot\xi}|^2\,d\xi$ under $\xi\mapsto\pi|\xi|^2/m$. Since $q_0>.6366$, the cited unit-circle operator input applies at $\rho=1$. Removing the diagonal in the arc bound costs at most one. A contradiction for every purported unbounded sequence yields the uniform finite-set bound after undoing dilation. Real weights are handled by absolute values. In growing boxes of periods the equal-weight average at fixed real $t$ converges to the periodic sum, by domination by the absolutely convergent Gaussian series and convergence of the relative overlap for each fixed translate. Multiplying by $t^m$ and taking $t\downarrow0$ yields the bound on center density, and the original packing conversion applies.

## Endpoint refinements

For the Poisson refinement I checked the derivative ratio $\alpha^2(C^2+Cc-2)/(C-c)^2$ of the kernel using the notation in [a12/poisson.md](../a12/poisson.md). It is below 11 at $C\ge1000$. Symmetry and the kernel mass bound give $\partial_y\Re U\le11\cdot10^{-6}vy$ up to height one. For $s\ge1/2$, $U'(s)\le0$, and $-U'\ge.4b$ if $v\le10^{-4}$. The drop change $-h'(s)V_s(y)/Z'(s)$ is therefore favorable on the right. On the left the derivative and far-height costs $228by$ and $36b$ are absorbed since $v>1/2$. For the slit version [a12/slit.md](../a12/slit.md), Cauchy's estimate gives $|U'''|\le4000b$ on $|y|\le1$ from $|U'|\le20b$ through height $1.1$. Vanishing on the right for the real part yields $|\partial_y\Re U|\le4000bvy$. The left-side derivative change costs at most an additional $154bvy$, and for $v\le10^{-4}$ one has $-U'\ge.9b$. The far-height loss $1.3\cdot10^{-5}$ leaves half of the uniform lower bound and enough for $b/20$.

In both arguments $V'_s\ge(5/13-300v)y\ge.3y$ when $v\le10^{-4}$ on $0\le y\le1$, by the explicit derivative at 1 and rectangular integration of $Z'''$. Consequently the extra derivative near the endpoint is at least $.06by$ and $.135by$, respectively. These give the claimed positive lower bounds on curvature even at $s=1$. In both cases $p-2b\le X(1)\le p-.2b$. The sine chord estimate $p-P(1-v)\ge v^2/3$ gives $E\le(4\sqrt3/3)(2b)^{3/2}<7b^{3/2}$. The linear cost $8b^{3/2}$ on the right suffices. Clipping the rightward contour shift at 1 is legitimate since $u\le3/4$. For the slit, the central rectangle proof still applies verbatim.

With $\rho=\sqrt b$, the respective improved gap factors replace $.99$ by $1-\eta$ with $\eta=12000\rho$ and $100\rho$. The tangent point $1+(1+\eta-60b)b$ gives the common lower bound $(.5+\eta-61b)b^2-14by^2$ for the gap cost. The Poisson left exponent divided by $b^2$ is at most $1.5-10499\rho$ and the minimum at least $1.5-10010\rho$ by completing the square with slope $(1-10009\rho)b$. For the slit the corresponding values are $-.5-74\rho$ and $-.5-69\rho$. The latter uses $U(s)=bs+O(20bs^2)$ with error at most $20bs^2$ and combined linear and rational loss at most $68\rho b(s+2b)$ for $s\in[-2b,0]$. The endpoint bound $1+\eta b-14b^2>1$ and the same residue comparison complete each argument.

For the stated packet thresholds, the independently verified slit gains in bits per dimension are as follows.

| Input threshold | $Y_0$ | Linear factor | Gain exceeds |
| --- | --- | --- | --- |
| $3.96$ | $4.023$ | $.99$ | $1.5\cdot10^{-11}$ |
| $2+\sqrt5$ | $4.295$ | $.99$ | $2.71\cdot10^{-12}$ |
| $3.96$ | $4.0222$ | $1-100\sqrt b$ | $1.5239\cdot10^{-11}$ |
| $2+\sqrt5$ | $4.2943$ | $1-100\sqrt b$ | $2.7579\cdot10^{-12}$ |
