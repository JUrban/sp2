# An effective inverse-square comparison

**Theorem.** For every $n\ge4096$ and every integer $.060n\le k\le.06125n$, the largest zero $s_0$ of $K_k$ gives
$$
 \boxed{\displaystyle
 \Delta_n < \min\left(\frac1{20},\frac{300}{n},\frac{30000000}{n^2}\right)
 K_k(1)\left(\frac{1-s_0}2\right)^{n/2}.}
$$
This strengthens the [inverse-dimension comparison](rate.md) beyond dimension $100000$. We continue that proof, including its notation. The additional checker is [quadratic.py](quadratic.py), run by **venv/bin/python sprint/a06/quadratic.py**. See [output](quadratic.log).

## The multiplier

Assume $n\ge100000$, write $w=1/n$, and set
$$
 Z(t)=1+12t^2,\quad Y(t)=(1-t^2)^4,\quad
 G_0=ZY,\quad G=Z(Y+8000000w^2).
$$
The [a03 angle estimate](../a03/tail.md) gives $.448<s<.455$, by evaluating its decreasing error bound $q(n)$ at $100000$ and using $\sigma\ge 2\sqrt{.06\cdot1.06}/1.12$. The multiplier is positive and decreasing on $[.430,.46]$, as its derivative with respect to $x=t^2$ is $(8-60x)(1-x)^3+12\cdot8000000w^2$ there. It is also positive on $[-1,s]$. The constant-term test **other** applied to $1+G_0$ verifies $[G_0 F]_0>[F]_0$. Since $ZF$ has nonnegative coefficients we have $[GF]_0>[F]_0$. The additional multiplier cost is therefore below $13\cdot8000000w^2$, which after the [quarter-factor comparison](../a03/tail.md) gives the result, once positivity is established.

For $0\le l\le2k+9$ let
$$
 y=(2k+9-b-l)/(2n)
$$
where $b\in\{0,1\}$ ensures an even numerator. The off-center check **other** applies [uniform linearization](tail.md) to $G_0 F$, keeping the top twelve terms of $p$ and treating indices $l<100$ individually. It gives nonnegative $C_l$ coefficients outside
$$
 .0009\le y\le .015 .
$$
Here $G_0$ has increasing-order even coefficients $1,8,-42,68,-47,12$, with all odd coefficients zero.

## Local fourth power

Take $D=\lfloor n/1000\rfloor\ge100$ and keep the top $D$ terms of $p$ to obtain $F_*=Rp_*$ as before. On the indicated strip we prove
$$
 \langle G_0F_*\rangle_l\ge-7900000w^2\langle ZF_*\rangle_l. \tag{1}
$$
We need only prove the corresponding estimate for $Y$ applied to each $C_i C_j$ of $F_*$ at output indices $l'=l,l\pm2$, since multiplication by $Z$ is a nonnegative matrix with just those shifts. As in [the earlier local calculation](rate.md), put
$$
 z=l'/n,\quad u=(i+j-l')/(2n),\quad d=(i-j)/(2n).
$$
We have
$$
 .09\le z\le.121,\quad .00033\le u\le.015,
 \quad |d|\le.0005,\qquad .11898\le z+2u\le .1225.
$$
Indeed $k-2\le i\le k$, $k-D\le j\le k-1$ and $l'$ differs from $l$ by at most two. In particular $u\ge.0009-.0005-13w/2$. All shifts required by the fourth power remain inside the admissible product range on the matching parity. The opposite parity is zero.

Use $W_-,W_+,W$ from the earlier local calculation, let $h=2w$, $v=1-W$, and write $\partial_\pm f=(f(z\pm h)-f(z))/h$. Under a shift by $a$ in $z$, $u$ shifts by $-a/2$ and $d,w$ stay fixed. The conjugated multiplication operator for $1-t^2$ is
$$
 L f=vf-h\sum_{\pm} W_\pm \partial_\pm f.
$$
The desired ratio for multiplication by $Y$ is $L^4 1$. Put
$$
 E=\sum_{\pm}W_\pm\partial_\pm W,\qquad
 B=\sum_{\pm}W_\pm\big((\partial_\pm W)^2+\partial_\pm E\big).
$$
Direct expansion yields
$$
 L^2 1=v^2+h E,\qquad L^3 1=v^3+3h v E-h^2 B.
$$
Using $\partial_\pm(vE)=v\partial_\pm E-E(z\pm h)\partial_\pm W$, the next expansion gives
$$
 L^4 1=v^4+6h v^2 E+
 h^2\left[-3v B+h\sum_{\pm}W_\pm(\partial_\pm W)^3+
 3\sum_{\pm}W_\pm(\partial_\pm W) E(z\pm h)-L B\right]. \tag{2}
$$

Bound $W,|W'|,|W_-'|+|W_+'|,|W''|$ throughout $|z'-z|\le3h$ by $K,A,C,D_2$ respectively. Define $H=KA$ and $Q=K(A^2+CA+KD_2)$. The mean-value theorem bounds $|\partial_\pm W|\le A$, $|E|\le H$ and $|E'|\le CA+K D_2$ where needed. Thus $|B|\le Q$ at the center and its neighbors. Since $L$ is the identity minus a nonnegative matrix with row sum $W$, $|LB|\le(1+K)Q$. The bracket in (2) has absolute value bounded by
$$
 J=(3|v|+1+K)Q+h K A^3+3 H^2 .
$$
We conclude
$$
 L^4 1\ge v^2(v^2-6hH)-h^2 J\ge-h^2(9H^2+J).
$$
The function **central** proves $L^4 1\ge-7900000w^2$ using either lower bound. It first uses the second estimate, then the first where $v^2>6hH$. This proves (1).

The derivative bounds in **estimates** are direct interval differentiations of [the rational factors](rate.md). For a product with logarithmic derivative $a$, its second derivative is its value times $a^2+a'$. The helper **dj** differentiates the logarithmic derivative of $r(z)$ with $u'=-1/2$. All bounds are computed on the shifted interval $z+2[-3,3]w$, $u-[-3,3]w$. The adaptive bisection treats all possible $z,u,w$ while retaining the whole $d$ interval. It discards only boxes outside the stated range of $z+2u$.

## Remainder

Use the identity at the end of [the inverse-dimension proof](rate.md) with $Y$ there replaced by $G_0$. This time $P=(G_0(t)-G_0(s))/(t-s)$ has degree nine. In the previous weighted coefficient estimate take $r_*=.13$. Each successive $X$ ratio is at most $r_*^2$ since $y\le.015$, $l/n\le.121$ and $w\le.00001$. Also $T_*=.055/r_*+r_*<1$. The sum of absolute coefficients of $P$ is at most $\sum_{i=1}^{10} i|[t^i]G_0|<2000$ by the monomial divided difference. Therefore $P$ costs at most 2000 in the weighted sum. Every index reached still lies below $k$ since $D\ge100$. The earlier bound $c_D/c_1\le3\cdot 6^{D-1}$ applies unchanged. Thus
$$
 \frac{|\langle PRE\rangle_l|}{\langle F\rangle_l}
 \le \frac{(s+r_*)\,2000(1+r_*)^2}{r_*^2}\frac{c_D}{c_1}r_*^D
 \le 50000\cdot .78^D < 100000 w^2,
$$
where $E$ in this display denotes $R-(t-s)p_*$. Use $n<1000(D+1)$ and the decrease of $(D+1)^2 .78^D$ for $D\ge100$. The middle term $G_0(s)(F-F_*)$ is nonnegative coefficientwise. Finally $ZF$ dominates $ZF_*$ and $F$ coefficientwise. Adding $8000000w^2 ZF$ covers (1) and the residual, completing the proof.
