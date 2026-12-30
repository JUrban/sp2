# Rescaling the angular certificate

The following applies to the certificates in [this directory](README.md). It adapts the [6999 argument](../../record/kiss.pdf), using the coupled polynomial and bisector method of [Kravatskiy](https://github.com/alexlegeartis/KissingNumbers/tree/de3e44d961d94798916849defe1ae330709b1f6d/upper_bounds). The exact calculations are for specific radii. All uses of angular positive definiteness are on unit spheres.

## Two sets of coordinates

Let $S=4+w/1000$, $0<w\le 200$, and
$$
q=2^{-29}\left\lfloor 2^{29}\frac{S}{2S-4}\right\rfloor .
$$
Here $19/20\le q<1$. Consider the following problem on a single unit sphere in dimension 16. Pairwise inner products are at most $1/(2q)$. A bound there also applies to the total number of neighbors of a packing site at **all** squared radii between four and $S$. Indeed the normalized directions at these radii have pairwise products bounded by
$$
 \frac{s+t-4}{2\sqrt{st}}\le 1-\frac2S\le\frac1{2q}.
$$
For the first inequality differentiate in both variables, using $s-t+4>0$ and $t-s+4>0$.

Multiply the unit vectors by $\sqrt q$. Denote these shorter vectors by $x,y,z$, and use
$$
 t=x\cdot y,\quad u=x\cdot z,\quad v=y\cdot z.
$$
Distinct products are at most $1/2$. For all actual triples, $G=q^3-q(t^2+u^2+v^2)+2tuv\ge0$. Use $t,u,v$ for the geometric terms defined next. In the angular polynomials use the normalized products $t/q,u/q,v/q$ along with coefficient vectors depending on the unnormalized products.

## Prices on a fixed pair

Fix distinct $x,y$. The sum of each charge $J$ over all other sites $z$ is at most its allowance $K$. Write $s=u+v$ in this section.

**Projections.** For any real $\alpha,\beta$, put $L=q(\alpha^2+\beta^2)/2+\alpha\beta t$, $h=\alpha u+\beta v$. Then
$$
 J=((h_+)^2-L)_+,\qquad K=(2q-1)L.
$$
For $k$ positive charges take $A=\sum h^2$ on the contributing set. Then
$$
 A^2\le2L\left\|\sum h z\right\|^2
       \le L\left((2q-1)A+\left(\sum h\right)^2\right)
       \le L(2q-1+k) A.
$$
This proves the assertion, including the trivial case of no positive charges. Use both signs of the sum, both signs of the difference, and the tilted directions in the input, averaging the two orders for each tilt.

**Integer bound.** For $L=q+t$ and $1\le r\le 7$ integer one can use
$$
 J=((r+1)(s_+)^2-(r+2)L)_+,\qquad
 K=r((r+1)-(r+2)L)_+.
$$
Indeed $s\le1$ and each positive term consumes strictly more than $L/(r+1)$ in the positive projection estimate with $(\alpha,\beta)=(1,1)$. There are at most $r$ such terms.

**Rank.** For $t\le0$, in the positive sum projection the smaller additional allowance $15(1-L)$ may be used, where $L=q+t$. It suffices to check $L>15/16$ because otherwise $15(1-L)\ge L$. The contributors have $s>\sqrt L$, and their projections perpendicular to $x+y$ have strictly negative pairwise products since $ss'/(2L)>1/2$. At most sixteen can occur by affine dependence in dimension fifteen. Indeed any affine dependence gives two disjoint nonempty positive combinations equal to one another, contradicting the sign of their product.

Suppose there are sixteen. Then $x,y$ are independent and some pair of contributors has nonnegative product after projection perpendicular to both. For that pair
$$
 \frac12\ge\frac{ss'}{2L}+\frac{(u-v)(u'-v')}{2(q-t)}.
$$
Putting $a=\sqrt L$ and using $|u-v|\le1-s$ gives
$$
 a(s+s'-2a)\le ss'-L\le \frac{L(1-a)^2}{q-t}.
$$
The sum of these two charges is at most $(1+a)(s+s'-2a)\le 1-L$ because $a(1-a)\le q-t$. Each of the other fourteen charges is at most $1-L$, as needed.
**Linear ramps.** For $J=(1+e(s-1))_+$ the adaptive slopes of [neighbors.py](../../record/kr/upper_bounds/neighbors.py) still apply. Use the proof in [inversion.md](../inversion.md) since the norms are at most one, the products are at most $1/2$, and the upper bound $1+t$ for $L$ is available.

On each of the 159 hats with $t\in[l,b]=[(i-1)/64,(i+1)/64]$, $-30\le i\le22$, use the same ramp with $e=16,64,256$ and the following revised count. Put
$$
 c=1-1/e,\quad D=\frac{(1-c)^2}{2(q-b)},\quad
 P=\frac{c^2}{2(q+b)},\quad M=\frac12-P+D,\quad
 L_0=q-\frac1{2(q+l)}-D.
$$
For positive contributors, $s>c$, $|u-v|\le1-c$. The squared residual norms after projecting away from $x,y$ lie between $L_0$ and $q-P$. The mutual residual products are at most $M$, by the same two-direction projection formula as in the rank proof. The pair is independent throughout these hats. If $M<0$, at most fifteen contribute. Squaring the sum of the residual vectors improves the bound to
$$
 \max(0,\lfloor 1-(q-P)/M\rfloor).
$$
Use the minimum of the two bounds. When $M\ge0$, $L_0>0$ and $14M^2<L_0^2$, put
$$
 b_0=M/L_0,\qquad p=(1+b_0)/(1+14b_0).
$$
The normalized residuals lie on a sphere in dimension fourteen with distinct products at most $b_0$. Apply $(X-b_0)(X+p)^2$ to these products. Its coefficients in normalized zonal polynomials are nonnegative, checked in [input.py](input.py) by elimination, with positive constant coefficient $(2p-b_0)/14-b_0p^2$. The allowance is the floor of $(1-b_0)(1+p)^2$ divided by this constant, taking the floor after division. In all cases a trivial upper bound of $N-2$ is available when excluding $N$ sites.

## The positive kernels

Set $m=N-1$. Use $P_k^{(n)}(1)=1$ for the zonal polynomial of degree $k$ in dimension $n$. Define
$$
 B(t)=\sum_{k\ge1} b_k P_k^{(16)}(t/q).
$$
For the rooted term take the two incident products to be $u,v$. Set $U=u/q$, $V=v/q$, $T=t/q$, $D=(1-U^2)(1-V^2)$. Put
$$
 A(u,v,t)=\sum_{k=0}^d Y_k(u,v)D^{k/2}
 P_k^{(15)}\left(\frac{T-UV}{\sqrt D}\right).
$$
Use polynomial continuation at $D=0$. The input $Y_k$ gives the upper triangle of a positive definite matrix in increasing monomial order, applied to the two power vectors at $u$ and $v$. Both $b$ and $Y$ have denominator $2^{232}$. At a fixed root the last two factors form a positive semidefinite kernel on its neighbors by the addition formula on the orthogonal sphere, with a separate radial factor on each side. Multiplication by the polynomial with coefficient matrix $Y_k$ preserves positivity.

Put $E(u)=A(u,u,q)$. For the mean over the three choices of root or edge write a bar. The mean over distinct ordered triples of
$$
 F=\frac{m-1}{m}\overline A+\overline B+
             \frac{\overline E+B(q)}m
$$
is nonnegative. For $A$ this uses the full sum at each root with the diagonal restored. For $B$ it uses the full sum over all pairs. The price for an edge is
$$
 C(t,u,v)=\sum_i p_i H_i(t)\big(K_i(t)-(N-2)J_i(t,u,v)\big)
$$
using the nonnegative prices of denominator $2^{42}$ and the hats $H_i(t)=(1-|a_i t-i|)_+$ of the indicated mesh $a_i$. The two orders in a tilted price are averaged. Summing over $z$ first shows that $C$ has nonnegative mean too. The certificate checks
$$
 F + C(t,u,v)+C(u,v,t)+C(v,t,u)+2^{-30}\le0
$$
on the necessary domain, a contradiction. Thus the upper bound is $N-1$.
## Verification details

Use [verify.sh](verify.sh). The first number of the checker input is $2^{29}q$. Every subsequent column has the same layout as for the [original second reader](../../record/verification.md). The support for a tilted hat and its two signed coefficients are in the witness. The other supports are enumerated by the function $\texttt{read\_prices}$ in [cover.cpp](cover.cpp). For these witnesses the degree is 36 and all tilted coefficients are in units of $1/64$.

In the first expansion, form the angular polynomial in $T,U,V$. To do this with the matrix in powers of $u,v$ multiply its $(i,j)$ entry by $q^{i+j}$, a positive diagonal congruence. After the expansion divide each monomial coefficient of total degree $k$ by $q^k$ to return to $t,u,v$. Do the same for the single-edge terms. Include $2^{-30}$ before upward rounding. The [first reader](input.py) uses the explicit Gegenbauer formula and top-degree coefficients in the power basis. It works throughout with integers by clearing common denominators. The [second reader](second.py) uses Kravatskiy's Clenshaw expansion and polar conversion. It compares all the integer inputs exactly, including all 159 allowances and the adaptive slopes.

The [first continuous check](cover.cpp) applies the [subdivision argument](../../record/verification.md) with $G$ above in place of the old determinant. In physical products the ambient cube is still $[-1,1/2]^3$. Discard any box with an upper endpoint below $-q$ or with a negative upper bound for $G$. On the rest one may use a nonnegative multiplier of $G$. In the power of the unit appearing in the constant term of $G$ use $q$ per factor, and use $q$ also on the three negative squares. All affine upper bounds for prices are formed as before, with the rescaled $L$ in the squares and the factor $2q-1$ on the ordinary projection allowance. The rank branch may be used on the whole support whenever chosen. Rounding the noninteger allowance upwards at the evaluation of a vertex preserves the upper bound. These changes do not increase the arithmetic size estimates in the verification notes. Assertions check the data bounds before the cover.

The [second continuous check](upstream.py) stages the vendored code in a temporary directory, changing the Gram relation, the projection squares and their allowances in the same manner. It uses full degree throughout. The scales of the box and determinant allow the same exact $q$ since the new input is multiplied by eight to obtain the numerator in units of $2^{-32}$. Both checks are internal to this project and share the geometric argument.
