# An even form from a weighted shell without a distance gap

This note gives a sufficient criterion for a perfect lattice to be even. In particular there is no assumption of rationality. The estimates on the four weighted sums in the hypothesis require a separate proof.

## Statement

Let $L\subset\mathbb R^{16}$ be a lattice of minimum squared length 4, with $15.95\le D=\operatorname{covol}(L)\le16$. Sum over one sign for each nonzero pair of opposite vectors. Set
\[
 s_x=|x|^2/4,\quad u_x=s_x-1,\quad h=3/16,\quad w_x=(1-u_x/h)_+,\quad Y=\{x:w_x>0\}.
\]
Define
\[
 n=\sum w_x,\quad R=\sum w_x u_x,\quad
 E=\sum_{x,y}w_x w_y \big(1-\cos(2\pi x\cdot y)\big).
\]
Here $E$ includes the diagonal. For unit vectors $v$ let $Y_j(v)$ be unit harmonic feature vectors with Gram kernel the normalized Gegenbauer polynomial $P_j$ for dimension 16. Put
\[
 Z=\sum_{j=2,4,6}\alpha_j\left\|\sum_x w_x Y_j(x/|x|)\right\|^2,\qquad
 (\alpha_2,\alpha_4,\alpha_6)=(255/11264,85/384,323/704).
\]

**Rounding lemma.** Assume
\[
 n\ge2100,\qquad R\le 9/2,\qquad E\le223000,\qquad E+6000 Z\le315000. \tag{1}
\]
Then there is a symmetric linear operator $A$ with $A L\subset L^*$, $x\cdot Ax\in2\mathbb Z$ for all $x\in L$, and $\|A-I\|_{\rm op}<1/2$. Consequently $x\cdot Ax=4$ on every shortest vector. If $L$ is perfect, then $A=I$ and $L$ is even.

The proof below uses the [projection estimates](projection.py) and the [Poisson estimates](shift.py). Their [first](projection.log) and [second](shift.log) logs give the exact comparisons. All coefficient tests use integers or rational numbers.

## Moment estimates

Fix any unit vector $v$ and write $t_x=(2v\cdot x/|x|)^2\in[0,4]$. For any polynomial $p(t)=\sum_{j=0,2,4,6} a_j P_j(\sqrt t/2)$, Cauchy–Schwarz gives
\[
 \sum_x w_x p(t_x)\ge n a_0-\sqrt Z\left(\sum_{j=2,4,6}a_j^2/\alpha_j\right)^{1/2}. \tag{2}
\]
Every polynomial of degree at most three has this expansion. The verifier expands $p(rt)$ with coefficients polynomial in $r$. To prove a lower bound $b$ with $z\ge\sqrt Z$, it checks $2100a_0-b>0$ and $(2100a_0-b)^2>z^2\sum_{j>0}a_j^2/\alpha_j$. All thresholds $b$ here are positive. Positivity on the specified intervals is checked using Bernstein coefficients and subdivision.

Let $U=13/20,\ V=19/20$ and use the polynomials
\[
 A_0(t)=(79/25)t(1-Ut)(1-t/4),\quad B_0(t)=(79/25)t(1-4t/5)(1-t/4),
 \quad C(y)=\frac{y(1-y)(1-y/(4V))}{(1/4)(3/4)(1-1/(16V))}.
\]
In particular $A_0\le1$ on $[0,4]$. Take the first applicable row of this table.
 
| Upper bound $z$ for $\sqrt Z$ | $e$ | $m$ |
|---:|---:|---:|
|4.3|438|532|
|4.6|435|492|
|4.9|425|465|
|5.2|415|435|
|5.5|395|410|
|5.8|370|384|
|6.1|350|346|
|6.4|330|301|
|6.7|300|254|
|7|280|186|
|7.25|260|104|

By (1) a row exists, and $E/e+5R<m$. For this comparison use $E\le\min(223000,315000-6000 z_{\rm prev}^2)$ with previous endpoint zero in the first row. The three lower bounds from (2) are
\[
 \sum w_x A_0(t_x)>m+4R,\qquad \sum w_x B_0(t_x)>4R,\qquad
 \sum w_x C(rt_x)>m+6R\quad(U\le r\le V). \tag{3}
\]
The checks use $9/2$ in place of $R$ on the right. The first estimate will give generation and later also control the norm of the form.

## Character energy

For any $y\in\mathbb R^{16}$ set $d(y)=\operatorname{dist}(y,L^*)$ and define
\[
 F(y)=\sum_x w_x\big(1-\cos(2\pi x\cdot y)\big).
\]
We claim the uniform bound
\[
 F(y)\ge e\min(1,16d(y)^2). \tag{4}
\]

First suppose $1/16\le r=d(y)^2\le3/4$. Subtract a nearest dual vector and take $v$ in the direction of the difference. Then the cosine has argument $\pm2\pi\sqrt{rt_xs_x}$ modulo $2\pi$. Replacing $s_x$ by 1 costs at most $2\pi\sqrt r\,u_x$ per unit of weight, by $\sqrt{1+u}-1\le u/2$. Use these lower bounds for $1-\cos(2\pi\sqrt a)$ on $0\le a\le4\max r$ in each row.

| Range of $r$ | Lower bound $p(a)$ |
|---|---|
|$[1/16,1/8]$|$19.73a-65a^2$|
|$[1/8,3/8]$|$-0.001+11.28a-21.2a^2+7.39a^3$|
|$[3/8,3/4]$|$-0.001+6.885a-10.948a^2+2.925a^3$|

The first follows from the quadratic and quartic terms of the cosine series, using the global upper bound $1-t^2/2+t^4/24$ for $\cos t$. For the others the program uses the Taylor polynomial through degree 48 for the cosine at a rational lower bound on $\pi$, with an additional Lipschitz error. The omitted series starts with a negative term and decreases in absolute value for the arguments used here. On each row (2) applied to $p(rt)$ gives a lower bound exceeding $e+2\pi\sqrt r\,(9/2)$. This proves (4) on the stated range.

For $0<d(y)<1/4$ use the same direction with length $1/4$. Term by term, shrinking this length to $d(y)$ shrinks the energy by at most the factor $16d(y)^2$ in the sense that the new energy is **at least** this multiple of the old one. Indeed $\sin t/t$ is positive and decreasing up to $\pi$ and $\pi|x|/4<\pi$ on $Y$. The estimate for length $1/4$ used only the chosen representative, so it remains valid even without a nearest-point condition. The case $d(y)=0$ is immediate.

For the remaining range we use Poisson summation. First $L^*$ has minimum squared length above $4/5$. Otherwise take $v$ along a nonzero dual vector of squared length $r\le4/5$. Either $t_x=0$ or $rt_xs_x\ge1$. Thus $1-4t_x/5\le1-1/s_x\le u_x$ in the latter case. Since $t(1-t/4)\le1$ on $[0,4]$, this contradicts (3) for $B_0$.

Here and below, for a list of coefficients $c_j$ use the radial function
\[
 f(x)=e^{-8s_x}\sum c_j L_j(16s_x),\qquad
 \widehat f(y)=(\pi/2)^8 e^{-\pi^2 |y|^2/2}\sum (-1)^j c_j L_j(\pi^2 |y|^2),
\]
where $L_j$ is the Laguerre polynomial of index 7 normalized at zero. Use the two lists [in this file](shift.json) divided by the common scale. They give functions $f,g$ with
\[
 \widehat f(y)\le0\quad(|y|^2\ge3/4),\quad
 \widehat g(y)\le0\quad(|y|^2\ge4/5),\quad
 g(x)\ge|f(x)-w_x/2|\quad(s_x\ge1).
\]
Also $\widehat g(0)>0$ and $2100+f(0)+g(0)-\widehat g(0)/15.95>450$.
For the compact ramp interval the verifier multiplies the required signs by $e^{8s}$ and bounds this exponential above and below by a finite Taylor sum with a geometric remainder. The other intervals are polynomial signs on rays after removing a positive exponential. If $d(y)^2\ge3/4$, Poisson summation now gives
\[
 f(0)+g(0)+\sum_x w_x\cos(2\pi x\cdot y)
 \ \le\ \sum_{x\in L}\big(f(x)\cos(2\pi x\cdot y)+g(x)\big)
 \ \le\ \widehat g(0)/D .
\]
The leftmost sum counts one sign, whereas the middle sum uses every vector. Hence $F(y)>450>e$, proving (4).

## The good lines generate

Call $x\in Y$ good if
\[
 d(x)<(1-u_x/2)/4,\qquad 4u_x+2\sqrt{1+u_x}\,d(x)<1.
\]
Write $b_x=\min(1,16 d(x)^2)$. If $x$ is bad then $b_x+5u_x\ge1$. For the first failed condition use $(1-u/2)^2\ge1-u$. For the second use $4(1-4u)^2/(1+u)\ge 1-5u$ on $[0,3/16]$, since $3-28u+69u^2>0$. By (4)
\[
 \sum_{\rm bad}w_x\le \sum w_x(b_x+5u_x)\le E/e+5R<m. \tag{5}
\]
In particular good lines span, since otherwise (3) for $A_0$ in a perpendicular direction would give a contradiction.

Let $M$ be the lattice generated by good lines. Its dual has minimum squared length above $U$. For a nonzero dual vector of squared length $r\le U$ repeat the $B_0$ test with $A_0$ instead, using integer projections on good lines and $A_0\le1$ on bad lines. This contradicts (3).

If $[L:M]=2$ then $2L\subset M$ and all projections against a vector of $M^*$ are half-integral. For such a vector of squared length $r\in[U,V]$, take $v$ in its direction and $y=rt_x$. Then $ys_x$ is a square of a half-integer and $y\le4V$. If $ys_x=0$ then $C(y)=0$. If $ys_x=1$ then $C(y)\le 6u_x$ by $C'(0)<6$ and $1-1/s_x\le u_x$. If $ys_x\ge9/4$ then $1<y\le4V$ and $C(y)\le0$. The remaining case $ys_x=1/4$ occurs only on bad lines and $C(y)\le1$ since $C$ is increasing on $[0,1/4]$. Thus (3) forces the minimum squared length of $M^*$ above $V$ in the index-two case.

Finally suppose $M$ were proper. Use $i=2$ if its index is two and $i=3$ otherwise. Take the radial function $f_i$ from [list two](../characters/index2.json) or [list three](../characters/index3.json) with the normalization above. With $f_i[1]$ denoting the value at squared length four, the checks give
\[
 \widehat f_i(0)>0,\quad\widehat f_i\le0
 \ \text{above squared length } V\ (i=2)\ \text{or } U\ (i=3),
 \quad f_i[1]>0,\qquad f_i(x)\ge0\ (s_x\ge1),
\]
\[
 f_i(x)\ge f_i[1](1-8u_x)\ (0\le u_x\le1/8),\qquad
 \frac{\widehat f_i(0)/(15.95 i)-f_i(0)}{2 f_i[1]}<
 \begin{cases}1479&i=2,\\1349&i=3.\end{cases}
\]
The slope test uses $e^a(1-a)\le1-a^2/2$ for $a\ge0$. On $Y$ we have $f_i(x)\ge f_i[1]w_x(1-8u_x)$ by applying the slope bound for $u_x\le1/8$ and nonnegativity beyond. Thus by Poisson summation on $M$ and $\operatorname{covol}(M)\ge15.95i$, the weight of the good lines is below $1479+8R\le1515$. By (5) it is at least $n-m>1550$, a contradiction. Hence $M=L$.
## Rounding and the operator norm

For each good line choose a nearest dual vector $b(x)$ to its chosen representative. On good lines
\[
 |b(x)\cdot y-b(y)\cdot x|\le d(x)|y|+d(y)|x|<1 .
\]
Indeed $\sqrt{1+u}\le1+u/2$, and the right hand side is strictly less than
\[
 \tfrac12\big[(1-u_x/2)(1+u_y/2)+(1-u_y/2)(1+u_x/2)\big]\le1 .
\]
Hence the integer pairings are equal. Any real relation $\sum c_x x=0$ on good vectors gives $\sum c_x b(x)=0$ by pairing against each good vector and using spanning. Thus $b$ extends to a symmetric operator $A$. Generation gives $AL\subset L^*$. Also $x\cdot b(x)$ is an integer at distance at most $4u_x+2\sqrt{1+u_x}\,d(x)<1$ from 4 on good lines. Hence $x\cdot Ax=4$ on them, and by generation and integrality the form is even on $L$.

If $\|A-I\|_{\rm op}\ge1/2$, take $v$ a unit eigenvector with corresponding eigenvalue of $A-I$ of magnitude at least $1/2$. For good $x$,
\[
 d(x)=|(A-I)x|\ge|v\cdot x|/2=\sqrt{s_x t_x}/2 .
\]
Thus $A_0(t_x)\le(79/25)t_x\le 16d(x)^2=b_x$ on good lines. On bad lines $A_0(t_x)\le1\le b_x+5u_x$. Summing contradicts (3) and (5). This proves the norm bound. On every shortest vector the even integer $x\cdot Ax$ then differs from $4$ by less than $2$. If the rank-one forms $xx^\top$ of the shortest vectors span the symmetric matrices, the equations $x\cdot (A-I)x=0$ give $A=I$, as claimed.

A lattice minimizing covolume among lattices of minimum squared length at least four is perfect. Otherwise take a nonzero symmetric matrix $T$ vanishing on all the shortest vectors as a quadratic form. Both nearby metrics $I\pm\epsilon T$ preserve the minimum for small $\epsilon>0$, using discreteness at the first shell and uniform control of the norm change elsewhere. Since $\det(I+\epsilon T)\det(I-\epsilon T)=\det(I-\epsilon^2T^2)<1$ for sufficiently small $\epsilon>0$, one of the two metrics decreases covolume. This is impossible at a minimum.
