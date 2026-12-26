# A polynomial bound for a 7D triple overlap

This is an additional shortcut in [triples.py](triples.py) for the [signed certificate](SIGNED.md). It is especially useful near equal angular cosines of about 0.4693, a second tight region apart from the regular simplex. We use the notation of [the uniform calculation](README.md), including the scaling by $M=10^6$. The angular polynomial $U$ may include the signed certificate's modification.

## Three cosines at most one half

Let $x,y,z$ denote the angular cosines, $D=1+2xyz-x^2-y^2-z^2$ the determinant, and $h=(1/2-x)+(1/2-y)+(1/2-z)$. Suppose all three cosines are at most $1/2$ and the largest shell is zero. In [Hesse's centering inequality](https://github.com/janahesse580-star/sphere-packing-7d/blob/cdcbd96729f96af0f2a95ff294624ad380a4825d/paper/caps.tex) use $Y_-=h$, $L_+=L=1/2+h$, $q_+=q=6-2h$ and the initial margin $0.12-h/2$. We need only $h<0.24$ since the overlap otherwise vanishes. Thus
$$
 A=p/q,\qquad p=0.72-3.24h,\qquad \beta=6/q.
$$
Only $h<2/9$ can give positive volume. Write $t=\sum h_i^2$ for the simplex statistic, using the same moments $m_j$ and signed sixth-degree polynomial coefficients $c_j$ as in [volume.py](volume.py). Then
$$
 M\Pi_3\le \frac{a}{b\sqrt D},\qquad b=216q^2 L^6,
$$
where
$$
 a=\frac{9.8696045M}{120}p^5\sum_{j=0}^6 c_j(p/36)^j L^{6-j}
   \sum_{k=0}^j \binom jk m_k q^k (L-q/3)^{j-k}.
$$
Indeed, the argument of the polynomial majorant for the radial integral is $(p/36)(1+q(t-1/3)/L)$. The code in [pointwise.py](pointwise.py) verifies the degree-eight polynomial $K(h)$ there is nonnegative and
$$
 (1/2+h/2)b^2 K(h)^2\ge a^2
$$
by rational Bernstein subdivision on $[0,2/9]$.

With $d_1=1/2-x,d_2=1/2-y,d_3=1/2-z$, put
$$
 r=1/2+h/2-D=\tfrac32\sum_i d_i^2-h^2/2+2d_1d_2d_3\ge0 .
$$
Also $D\ge1/2+h/2-h^2\ge1/2$, by expanding the determinant and using $3\sum_{i<j}d_i d_j\ge2d_1d_2d_3$. Thus $\sqrt{1+r/D}\le1+r$ and
$$
 M\Pi_3\le K(h)(1+r).
$$
This polynomial has degree at most ten on each axis. The verifier expands $K(3/2-x-y-z)$ by the multinomial theorem and multiplies by $1+r=5/4-(x+y+z)/2+x^2+y^2+z^2-2xyz$. It proves $U+K(h)(1+r)\le-\epsilon$ on the ordered region in $[1/2-2/9,1/2]^3$ with $h<2/9$ by upward-rounded Bernstein subdivision at scale $10^8$. Only the initial box with interval indices $(6,6,6)$ can contain this region. The ordinary traversal also verifies $U\le-\epsilon$ throughout that initial box under the determinant constraint, covering the rest where the overlap vanishes.

## Mixed signs near the regular simplex

Suppose now that each cosine differs from $1/2$ by at most $0.005$. Set $h=\sum|u-1/2|$. Each partial derivative of $D$ has absolute value below one on this cube, so $D\ge1/2-h$. In the centering inequality take the legitimate weaker inputs
$$
 Y_-=0,\quad q_+=q=6+2h,\quad L_+=L=1/2+h,\quad A=0.12-h/2,\quad\beta=1 .
$$
[regular.py](regular.py) verifies
$$
 M\Pi_3\le 2.5939219-42h
$$
for $0\le h\le0.015$. It uses the same inner binomial sum as above with numerator prefactor $9.8696045 M A^5/120$, summand multiplier $c_j A^j(qL)^{6-j}$ and denominator $(qL)^6\sqrt{1/2-h}$. It squares after checking positivity of the linear bound and verifies the resulting polynomial inequality by Bernstein subdivision. Each applicable piece of $U+2.5939219-42h+\epsilon$ has nonpositive exact Bernstein coefficients on its corresponding part of the small cube. We use this check on shell zero for the remaining initial boxes whose three interval indices all lie in $\{6,7\}$. This includes the case of three positive deviations.

## Arithmetic in the signed certificate

The original traversal remains available unchanged. In its optional modified mode the initial determinant scale increases from $10^7$ to $10^{10}$, its checked integer magnitude bound increases from $10^8$ to $10^{11}$, and the maximum integer multiplier decreases from $10^9$ to $10^7$. Only the sign and positivity of this multiplier matter to the argument. Each polynomial axis has degree at most 13, with actual maximum 12. All scaled initial volume polynomial coefficients have checked magnitude below $2^{48}$, including the supplementary check using $K$. Hence subdivision before shifting stays below $2^{62}$ in absolute value, and the original signed 64-bit bounds on the multiplier test still apply.

## Other shells

The [nested certificate](NESTED.md) also uses the all-nonpositive-deviation shortcut at larger shells. On a triple of largest shell $s$ put $d=E_s/2-1$. The centering bound allows the choices
$$
 M_0\le0.12-d-h/2,\qquad Y_-=h+d,\qquad L=1/2+h,\qquad q=6-2h.
$$
This follows by taking $X_-=d$ in Hesse's box inputs at a point. Use
$$
 c=6+2d,\qquad p=6(0.12-d)-d^2-3.24h,\qquad A=p/q,\qquad\beta=c/q .
$$
Only $0\le h<(6(0.12-d)-d^2)/3.24$ can contribute. In the first section's formulas for $a,b$ replace $36$ by $c^2$ and $216$ by $c^3$. The code verifies the corresponding polynomial $K_s$ on this shorter interval and uses the same determinant argument. The initial interval with index 6 extends down to $-1$ on shells one and two, covering the whole required region. The verifier applies the shortcut only to nets of degree at least ten, and retains the original traversal elsewhere.
