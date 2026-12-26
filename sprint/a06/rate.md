# An effective inverse-dimension comparison

**Theorem.** For $n\ge4096$ and every integer $.060n\le k\le.06125n$, write $s_0$ for the largest zero of $K_k$. Then
$$
 \boxed{\displaystyle
 \Delta_n<\min\!\left(\frac1{20},\frac{300}{n}\right)
       K_k(1)\left(\frac{1-s_0}2\right)^{n/2}.}
$$
This strengthens the [one-twentieth comparison](tail.md) for all $n>6000$. The proof uses the same weighted angle. All extra numerical checks are in [rate.py](rate.py). Run **venv/bin/python sprint/a06/rate.py**. See [output](rate.log).

Use the notation of [the uniform calculation](tail.md), in particular $w=1/n$, $R=C_k+2C_{k-1}+C_{k-2}$, $p=R/(t-s)$, $F=Rp$. For $n\ge6000$ we use
$$
 Y(t)=(1-t^2)^2,\qquad G=Y+342w.
$$
This is positive on the whole real axis and decreasing on the retained radial interval. The constant-term test **other** verifies
$$
 [YF]_0/[F]_0>.287
$$
by applying the formula for **red** in [the uniform calculation](tail.md) to $Y+1$, on an $8\times8$ subdivision of the degree and angle intervals. Hence the additional factor from $G$ is less than $342w/.287<1200w$, giving the result by the [quarter-factor comparison](../a03/tail.md) once positivity is proved.

## The only strips needing a new estimate

It suffices to show nonnegative coefficients in the $C_l$ basis. Write $\langle f\rangle_l$ for these coefficients, to distinguish them from $[f]_l$ in the $H_l$ basis. For each output $0\le l\le2k+3$, set $z=l/n$ and
$$
 y=(2k+3-b-l)/(2n)
$$
where $b\in\{0,1\}$ ensures an even numerator. The earlier finite ratio checks for $RV$, using the top six terms of $p$, verify the off-center estimates in the following table. They are applied on a $4\times4$ subdivision in $k/n,s$.

| Dimensions | Tested polynomial before multiplication by $F$ | Remaining strip |
|---|---|---|
| $6000\le n<10000$ | $Y+.034$ | $.00225\le y\le .004$ |
| $n\ge10000$ | $Y$ | $.002\le y\le .005$ |

Since $F$ itself has nonnegative $C_l$ coefficients and $342w>.034$ in the first case, this suffices outside those strips.

Put $D=\lfloor n/300\rfloor\ge20$, retain the top $D$ terms $p_*=\sum_{a=1}^D c_a C_{k-a}$ of $p$, and write $F_*=Rp_*$. We prove on the remaining strips
$$
 \langle YF_*\rangle_l\ge-340w\langle F_*\rangle_l. \tag{1}
$$
Each product $C_i C_j$ in $F_*$ uses $k-2\le i\le k$ and $k-D\le j\le k-1$. Define
$$
 u=(i+j-l)/(2n),\qquad d=(i-j)/(2n).
$$
The strip conditions imply
$$
 .11\le z\le.119,\qquad .00008\le u\le.005,\qquad |d|\le.00167 .
$$
Indeed $u\ge y-(5w+1/300)/2$. The numerical lower bound follows separately in the two rows. We have $l>|i-j|$ and $i+j>l$. Wrong parity gives zero before and after multiplication by $Y$.

## Local calculation

Write $b_l=\langle C_i C_j\rangle_l$ on its admissible parity. The [product formula](README.md) gives
$$
 r(z)=\frac{b_{l+2}}{b_l}
 =\frac{.5+z+2w}{.5+z}
 \frac{(z+w)(z+2w)}{(1+z)(1+z+w)}
 \frac{1+z+u}{.5+z+u+w}\frac{u}{.5+u-w}
 \prod_{\pm}\frac{.5+z/2\pm d}{z/2\pm d+w}.
$$
Here $u$ varies with $z$ with derivative $-1/2$. The function **ratio** regroups the rational factors and returns both $r$ and its logarithmic derivative. In the $C_l$ basis multiplication by $t$ takes an input coefficient vector $X$ to
$$
 (TX)_l=a(z)X_{l-1}+b(z)X_{l+1},
 \qquad a(z)=\frac{z}{1+2z-2w},\quad b(z)=\frac{1+z}{1+2z+2w}.
$$
For $T^2$ conjugated by the diagonal sequence $b_l$, the two outer weights and row sum are
$$
 W_-=a(z)a(z-w)/r(z-2w),\qquad W_+=b(z)b(z+w)r(z),
$$
$$
 W=W_-+W_++a(z)b(z-w)+b(z)a(z+w).
$$
Thus the coefficient ratio for $Y$ equals
$$
 \frac{\langle Y C_i C_j\rangle_l}{b_l}
 =(1-W)^2+W_-(W(z-2w)-W)+W_+(W(z+2w)-W). \tag{2}
$$

For $u\ge.0005$, all the shifted ratios needed in (2) are interior. The mean-value theorem bounds the right side below by $-340w$ if
$$
 (1-W)^2+w\left(340+2W_+W'(z_+)-2W_-W'(z_-)\right)\ge0
$$
for $z_+\in[z,z+2w]$, $z_-\in[z-2w,z]$. This is precisely **central** in the checker. The function **weights** differentiates products by the logarithmic derivative rule. The test accepts either a positive parenthesis or a positive whole expression. Subdivision of the three intervals for $z,u,w$ is adaptive. Each terminal box uses the full interval for $d$.

For $.00008\le u\le.0005$ we need only $W(z-2w)>2$ and $W_+<.01$, checked in **constants**. The other two terms of $W$ apart from $W_-,W_+$ have sum below $.25$ since $a<.12$, $b<1$ at the arguments used. In expanding $1-2W+(T^4 b)_l/b_l$, keep just $W_-W(z-2w)$ from the last term. This gives a positive result, including when a shift to the right reaches the end of the support. This proves (1) by positive combination.

## Remainder

Write $P=(Y(t)-Y(s))/(t-s)=(t+s)(t^2+s^2-2)$ and $E=R-(t-s)p_*$. The exact identity
$$
 YF=YF_*+Y(s)(F-F_*)+P R E
$$
retains a nonnegative middle term. We prove $|\langle PRE\rangle_l|<w\langle F\rangle_l$ on the strips.

First $c_D/c_1\le3\cdot 6^{D-1}$. Indeed the $A_j$ in [the coefficient recurrence](tail.md) satisfy $.0508<A_j<.055$ for $-D\le j\le-1$. For the lower bound use $(.06-1/300)/(1+2(.06-1/300))$ and for the upper bound use $A_{-1}$. Also $1/c_2<.0056$. The recurrence gives upper bounds $q_a$ on $c_a/c_{a-1}$ by
$$
 q_2=\frac{.455+.11}{.0508},\qquad
 q_a=\frac{.455+.0056\,\mathbf1_{a=3}-.945/q_{a-1}}{.0508}\quad(3\le a\le6).
$$
Their partial products divided by $6^{a-1}$ are below three, $q_6<6$, and the ratio stays below six thereafter.

Use $r_*=.075$ and assign weight $r_*^a$ to $C_{k-a}$, taking the weighted sum of absolute coefficients. The residual $E$ has only two terms. At $k-D$ its coefficient is positive (the omitted next term times $A_{-D-1}$), at most $s c_D$ by subtracting $B_{1-D}c_{D-1}$. At $k-D-1$ its coefficient is $-B_{-D}c_D$. Thus its weighted sum is at most $(s+r_*)c_D r_*^D$. Multiplication by $t$ on the indices needed for $PE$ costs at most $T_*=.055/r_*+r_*$, since the upward weight $A_j$ is below $.055$ throughout. This gives a cost at most $(T_*+s)(T_*^2+2)$ for $P$.

Compare the products of $R$ with $PE$ to a single term in $F$. For odd $l$ use $c_1 C_kC_{k-1}$, and for even $l$ use $2c_1 C_{k-1}^2$. Both have the smallest possible imbalance. In the notation $X_mY_h$ of [the linearization proof](tail.md), the imbalance factor only decreases as the imbalance increases. Each step decreasing $m$ by one costs at most $r_*^2$ since $m/n\le y\le.005$, $z\le.119$, $w\le1/6000$. Thus the coefficient of $C_{k-a}C_{k-b}$ in output degree $l$ relative to the reference product is at most $r_*^{a+b-2}$ for every term needed in $PRE$, all of which have $a+b\ge D-3$. Inadmissible terms give zero. The weighted sum of $R$ is $(1+r_*)^2$. We conclude
$$
 \frac{|\langle PRE\rangle_l|}{\langle F\rangle_l}
 \le \frac{(s+r_*)(T_*+s)(T_*^2+2)(1+r_*)^2}{r_*^2}
 \frac{c_D}{c_1} r_*^D
 \le 200\cdot .45^D < 1/n.
$$
For the last inequality use $n<300(D+1)$ and the decrease of $(D+1).45^D$ for $D\ge20$. Together with (1) this proves nonnegativity after adding $342wF$, completing the argument.
