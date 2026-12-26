# Lattices with prescribed short lengths through squared length seven

**Theorem.** Suppose a lattice in $\mathbb R^{16}$ has no nonzero squared lengths in $(0,4)$, $(4,6)$ or $(6,7]$. Then its covolume is at least 16, with equality only for the Barnes–Wall lattice up to isometry.

This improves the cutoff in the [two-gap proof](lattice-gaps.md). The proof below uses the contact lower bound and the treatment of the even case from that note. Those results are separate from the generation argument we replace here. This is a research draft for independent review.

## 1. A contact graph lemma using only the gap from 4 to 6

Suppose the nonzero squared lengths in a lattice $L$ are 4 or at least 6. Let $S$ be its shell of squared length four, $N=|S|$, and assume $N\ge n=4288$. As in Section 1 of the two-gap proof, this holds if the covolume is at most 16. For $x\in S$ put
\[
 A_x=\{y\in S:x\cdot y=2\},\qquad d_x=|A_x|.
\]
These are the common contacts of 0 and $x$. The involution $y\mapsto x-y$ makes $d_x$ even. For any two points in $S$ their inner product belongs to
\[
 \{-4,-2\}\cup[-1,1]\cup\{2,4\},
\]
by considering the shorter of the sum and difference. Call a pair *fractional* when its inner product is nonintegral.

**Lemma.** If there is a fractional pair, then there is such a pair $x,z$ with $d_x,d_z\ge128$.

Use the normalized Gegenbauer polynomials $P_j=P_j^{(16)}$ and the harmonic expansions from Section 2 of the two-gap proof,
\[
\begin{split}
 D(t)&=t^2(t^2-1/16)(t^2-1/4)=1/3072+\sum_{j=2,4,6} a_jP_j(t),\\
 (a_2,a_4,a_6)&=(255/11264,85/384,323/704),\\
 Q_u(t)&=t^2(t^2-u)=c_0+c_2P_2(t)+c_4P_4(t),\\
 (c_0,c_2,c_4)&=(1/96-u/16,(3/10-u)15/16,17/24).
\end{split}
\]
Take $u=1/16$ in this section. Put $t=x\cdot z/4$ on pairs. Write $D_*$ for $D$ on fractional pairs and zero elsewhere. We have
\[
 0\le D_*\le 1/4096,\qquad
 Q_u(t)+4D_*\le 0
\]
on fractional pairs, using $t^2\le 1/16$ and $t^2(1/16-t^2)\le1/1024$. In particular the error in the degree-six estimate has a compensating term in the degree-four estimate.

Suppose the lemma fails and let $U=\{x\in S:d_x\le126\}$, of size $m\ge2$ by antipodality. Every fractional pair touches $U$. Let $Z$ be the average of $D_*$ over $U\times S$. For $T=S,U$ let $h_j(T)$ be the average of the degree-$j$ unit harmonic feature vectors over $T/2$. Their inner products recover $P_j$. The contribution from equal and opposite pairs to $D$ has sum $4320|T|/3072$. All other contributions are from $D_*$. Counting each fractional pair at most twice gives
\[
\begin{split}
 \sum_j a_j\|h_j(S)\|^2
 &\le \frac{4320-N}{3072N}+\frac{2mZ}{N}
 \le \frac{32/3072+2mZ}{n},\\
 \sum_j a_j\|h_j(U)\|^2
 &\le \frac{4320-m}{3072m}+\frac1{4096}\le \frac{4320}{3072m}.
\end{split}
\]
For $j=2,4$, $P_j(t)\le 1/5$ on $[-1/2,1/2]$, by convexity in $t^2$ and the endpoint values. Thus $\|h_j(U)\|^2\le (m+8)/(5m)$. Since $0<c_4/a_4<c_2/a_2$, it follows that
\[
 \sum_{j=2,4}\frac{c_j^2}{a_j}\|h_j(U)\|^2\le A(m)
 :=\min\left\{B\frac{m+8}{5m},\ \frac{C}{m}\right\},
\quad B=\sum_{j=2,4}c_j^2/a_j,\quad C=\frac{4320}{3072}(c_2/a_2)^2.
\]

On $U\times S$, averaging $Q_u$ and applying Cauchy–Schwarz gives
\[
 c_0-\sqrt{A(m)(32/3072+2mZ)/n}
 \le \mathbb E_{U\times S}Q_u(t)
 \le \frac{15/8+126(3/32)}n-4Z .
\]
Indeed each row contains two antipodal or equal entries and at most $2\cdot126$ entries $t=\pm1/2$.

Put $g=nc_0-15/8-126(3/32)>0$. The contradiction required is
\[
 (g+4nZ)^2> n A(m)(32/3072+2mZ).
\]
On $[2,145]$ the first expression in the minimum defining $A$ gives a convex function of $m$ on the right, a sum of a constant and nonnegative multiples of $m$ and $1/m$. On $[145,\infty)$ the second expression gives a decreasing bound, and at 145 is at most the first. Use the first expression at 2 and 145. In the first case left minus right is increasing in $Z$ and positive at 0. In the second it is decreasing up to $1/4096$ and positive there. These rational comparisons prove the lemma.

## 2. Integrality from the short lengths

Now impose the full hypotheses, so all fractional inner products have absolute value **strictly below** $1/2$. Suppose $x,z$ form the fractional pair from the lemma.

For $y\in A_x$ both $y\cdot z$ and $(x-y)\cdot z$ must be of absolute value below $1/2$. Indeed they sum to a nonintegral number of that size. If either is a nonzero integer, the other would have to be fractional with absolute value above $1/2$. Likewise for $x$ against $A_z$. In fact
\[
 |y\cdot w|<1/2\qquad(y\in A_x,\ w\in A_z).
\]
To see this form the two by two matrix of inner products of $y,x-y$ against $w,z-w$. All its row and column sums have absolute value below $1/2$. A nonzero integer entry forces its row and column partners to be its negatives. This would force the entire matrix to alternate in sign with total zero, contradicting $x\cdot z\ne0$.

For $y$ uniform on $A_x$ the vectors
\[
 U=(y-x/2)/\sqrt3
\]
are an antipodal unit code in $x^\perp$. Its inner products aside from $\pm1$ are $0,\pm1/3$. Indeed for $y,y'\in A_x$ both $y\cdot y'$ and $y\cdot y'-2=(y-x)\cdot y'$ are allowed, hence $y\cdot y'\in\{-2,0,1,2,4\}$. This part only uses the first gap. Put $T_x=\mathbb E UU^\top$, of trace one. For independent copies the second moment of their inner product is $b=\operatorname{tr} T_x^2$ and the fourth is $b/9+16/(9d_x)$. Positivity of degree four in dimension 15 gives
\[
 0\le b/9+16/(9d_x)-(6/19)b+3/323,\qquad
 b\le\frac{16/(9d_x)+3/323}{6/19-1/9}\le\frac{77}{680}.
\]
The same holds for $T_z$.

Write $X=xx^\top/4$ and $R_x=T_x+X/7$. We have $\mathbb E yy^\top=3T_x+X\succeq 3R_x$. Independent uniform $y,w$ as above give
\[
 9\operatorname{tr} R_xR_z\le\mathbb E (y\cdot w)^2\le1/4.
\]
But $\operatorname{tr} R_x=8/7$, $T_x X=0$, and Cauchy–Schwarz on the 16 eigenvalues gives
\[
 \frac{(16/7)^2}{16}\le\operatorname{tr}(R_x+R_z)^2
 \le 2(77/680+1/49)+2/36 < \frac{16}{49}.
\]
Thus all pairs in $S$ have integral inner product.

## 3. Generation by the shortest vectors

Assume still $N\ge4288$. Let $L_0$ be the integer span of $S$. Suppose there is a shortest vector $v$ outside $L_0$. Set $r=|v|^2$, which is 6 or greater than 7. As in the two-gap proof,
\[
 |v\cdot x|\le 2,\qquad v\cdot(x+y)\le4+x\cdot y\qquad(x,y\in S).
\]
In particular distinct $x,y$ with $v\cdot x,v\cdot y>3/2$ have inner product 0, 1 or 2.

For any unit direction $e$ and $t_x=e\cdot x/2$ we have, by integrality and the calculation with $D$,
\[
 \mathbb E_{x\in S} Q_u(t_x)\ge
 c_0-\sqrt{\frac{32}{3072n}\left(\frac{c_2^2}{a_2}+\frac{c_4^2}{a_4}\right)}. \tag{1}
\]
When averaging over two directions with mutual inner product $2/3$, the quantity inside the square root can be multiplied by $3/4$. The squared norm of the mean of their two degree-$j$ feature vectors is $(1+P_j(2/3))/2<3/4$ for $j=2,4$.

### Squared length 6

Take $e=v/\sqrt6$, $u=3/32$ and $V=1/6$. On $S$ we have $t_x^2\le V$. The set $A=\{x:v\cdot x>3/2\}$ consists of points with $v\cdot x=2$, since $|v-x|^2=10-2v\cdot x$ must be 6 or greater than 7. Off $\pm A$ we have $t_x^2\le u$, so (1) forces $A$ to be nonempty. Take $x\in A$. Then $v-x$ is another shortest vector outside $L_0$ and its direction has inner product $2/3$ with $e$. For either shortest vector there are at most 286 members of the corresponding $A$, by the projected degree-four polynomial in Section 3 of the two-gap proof. In particular for each direction the average of $Q_u$ is at most $2\cdot286V(V-u)/n$. This contradicts (1) averaged over both directions, with the factor $3/4$ just proved.

### Squared length at least 7

Take $e=v/\sqrt r$, $u=9/112$, $W=7/64$, $V=1/7$. We have $t_x^2\le V$. For $h=u,W$ consider the set with $t_x>\sqrt h$. Such points have $v\cdot x>3/2$. After projecting $x/2$ to $e^\perp$ and normalizing, the pairwise inner products of distinct points lie in the three intervals
\[
 \left[\frac{p-V}{1-V},\frac{p-h}{1-h}\right],
 \qquad p=0,1/4,1/2.
\]
Indeed the projected product $(p-ab)/\sqrt{(1-a^2)(1-b^2)}$ is decreasing in $a,b$ on $[\sqrt h,\sqrt V]$ because $pa-b<0$ and $pb-a<0$ there.

For each row of the following table the polynomial $1+\sum_{j=2}^5 b_j P_j^{(15)}$ is nonpositive on all three intervals. Its value at one bounds the cardinality by harmonic positivity, giving the last column after rounding down.

| $h$ | $b_2$ | $b_3$ | $b_4$ | $b_5$ | Count at most |
|---|---:|---:|---:|---:|---:|
| $9/112$ | $49/2$ | 113 | 0 | 454 | 592 |
| $7/64$ | 26 | $443/5$ | $134/5$ | 354 | 496 |

For example, split each interval into four equal subintervals and expand in the degree-five Bernstein basis on each. All coefficients are strictly negative. Thus by antipodality
\[
 \mathbb E Q_u(t_x)\le
 \frac2n \big(496 V(V-u)+(592-496)W(W-u)\big)
 =\frac{2}{n}\frac{4241}{8} V(V-u),
\]
strictly below (1). This completes the generation proof.

## 4. Conclusion and checks

If the covolume is at most 16 we have proved $L=L_0$, so $L$ is even. The even lattice bound and uniqueness argument of Sections 3 and 4 of the [two-gap proof](lattice-gaps.md) give the theorem. Only the upper endpoint of the second forbidden interval and the analogous coset argument required the new work.

Run the following using ordinary Python 3 to check the arithmetic here and in the preceding calculations. The [new checker](seven_check.py) uses exact fractions. It converts the polynomials on the indicated subintervals to Bernstein coefficients using forward differences. [Output](seven.log).

~~~sh
python -B certificate16.py
python -B contact_check.py
python -B seven_check.py
~~~

This argument applies to lattices. It uses closure under subtraction in the lemmas on common contacts, and supplies no reason for a general lattice of density at least that of Barnes–Wall to have the two asserted gaps.
