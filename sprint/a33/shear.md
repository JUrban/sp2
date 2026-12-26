# A sheared Gaussian packet reaches the unit-circle ratio 3

**Theorem.** Let $n=2m$, and let $X_i$ be a finite family for which the real Gaussian matrices satisfy $\|A_c\|_{2\to2}\le M(1+c^{-m})$ for $c>0$, where $A_z(i,j)=\exp(-\pi z\|X_i-X_j\|^2)$. If $z=a+ib$ with $a,b>0$, $a^2+b^2=1$ and $D=b/a\ge3$, then
$$
 |z-i|^m\|A_z\|_{2\to2}\le2M.
$$
This has no separation or dimension requirement. It supplies the normalized slit hypothesis at $Y_0=3.082$, using $Y_0-1/(4Y_0)>3$. The [existing localized contour proof](../lead/exponent/finite.md) requires $Y_0\ge3.7$, so taking $Y_0=3.7$ is immediate. Using the full extension to $3.082$ requires changing the contour estimates.

## Proof

Use the notation of [the lead packet proof](../lead/exponent/arc.md#the-unit-circle) and write $K_c(x)=\exp(-\pi c\|x\|^2)$,
$\ell=(1-b)/a$, $v_{ik}=X_i-X_k$ and $u_{ik}=(X_i+X_k)/2$.
Put $1\le p\le D$ and $\lambda=\sqrt{(D-p)/2}$. Add a second vector $y\in\mathbb R^n$ to the packet variable $x\in\mathbb R^n$ and use the two functions
$$
 F_j(x,y)=K_{\ell/2}(x)K_{1/2}(y-\lambda x)e^{2\pi i\langle X_j,x\rangle},
$$
$$
 H_{ik}(x,y)=K_{\ell/2}(v_{ik})K_{p/2}(x-v_{ik})
 K_{1/2}(y+\lambda x-2\lambda v_{ik})e^{2\pi i\langle u_{ik},x\rangle}.
$$
The identity
$$
 \int K_{1/2}(y-u)K_{1/2}(y-v)\,dy=K_{1/4}(u-v)
$$
gives three different effects.

* In the mixed $H_{ik},F_j$ product the $y$ integral is $K_{\lambda^2}(x-v_{ik})$. Since $p/2+\lambda^2=D/2$, the original overlap identity is unchanged.
* In the $F_j,F_l$ product the $y$ integral is 1. Hence $\langle F_j,F_l\rangle=\ell^{-m}K_{1/\ell}(X_j-X_l)$.
* In the $H_{ik},H_{jl}$ product the $y$ integral is $K_{\lambda^2}(v_{ik}-v_{jl})$. Put $P=X_i-X_j$, $Q=X_k-X_l$ and $G=P-Q=v_{ik}-v_{jl}$. In modulus, after stripping the two coefficients $K_{\ell/2}(v_{ik})K_{\ell/2}(v_{jl})$, the overlap is
$$
 p^{-m} K_{p/4+\lambda^2}(G) K_{1/p}((P+Q)/2)
 =p^{-m} K_C(G)\sqrt{K_{1/p}(P)K_{1/p}(Q)},
 \qquad C=\frac{2D-p-1/p}4 .
$$
Here ordinary Gaussian integration in $x$ gives the width $p$ and frequency difference $(P+Q)/2$. The parallelogram law gives the last equality.

Choose $p=1$, so $C=(D-1)/2\ge1$. For any complex vector $u$, let $v=A_z u$, $F=\sum_j |v_j|^2 F_j$ and $H=\sum_{ik}\overline{u_i}u_k H_{ik}$. The mixed product gives
$$
 \langle H,F\rangle=(2a)^m\|v\|_4^4,\qquad
 \|F\|^2\le2M\ell^{-m}\|v\|_4^4.
$$
Indeed, the mixed $x$ integral has width $(D+\ell)/2=1/(2a)$ and center $bv_{ik}$. Including the coefficient, the real factors give $K_a(X_i-X_j)K_a(X_k-X_j)$ and the phase is $\pi b(\|X_i-X_j\|^2-\|X_k-X_j\|^2)$.

In the $H$ norm replace the geometric mean by the arithmetic mean. Exchange $i,k$ and $j,l$ simultaneously to see that the two sums of absolute values agree. For fixed $i,j$ use the translated Gaussian bound at $C$ in $k,l$, and put $r_i^2=|u_i|^2\sum_k |u_k|^2 K_\ell(X_i-X_k)$. This gives
$$
 \|H\|^2\le2M\langle r,A_1 r\rangle
 \le4M^2\|r\|_2^2\le8M^3\ell^{-m}\|u\|_4^4 .
$$
Cauchy–Schwarz and $2a\ell=|z-i|^2$ prove the result in $4\to4$. The same estimate holds for $A_z^*=\overline{A_z}$, so the spectral radius of $A_z^* A_z$ gives the claimed $2\to2$ bound, as in [the operator argument](../a13/packets.md#operator-norm-without-partitioning-the-weights).

## Use with radial estimates

The sheared absolute overlap has the same four-point form as in [the five-point proof](../a14/duplicate.md), with
$$
 t=1/p,\qquad h=(2D-p+\ell)/4,\qquad C=(2D-p-1/p)/4 .
$$
Thus the determinant condition $h=1$ occurs at $D=2.4$ when $p=1$. The triangle method of [Astra 26](../a26/README.md) is a candidate for getting close to this threshold.

The [four-point extension](radial.md) implements this with three-row cap estimates and obtains $D\ge2.40058$ when $q\ge.6366195$, including [a version outside the unit circle](radial.md#extension-outside-the-unit-circle).

## A finite consequence without spherical bounds

Taking only the ratio 3 theorem above, the [localized slit theorem](../lead/exponent/finite.md#variable-slit-and-alternative-envelope) at $Y_0=3.7$, $c=.318$ gives
$$
 -\frac{\log_2\Delta_n}n\ge\tfrac12\log_2(2\pi/e)+1.1523\cdot10^{-10}
 \qquad(n\ge2\cdot10^{24}).
$$
Indeed $Y_0-1/(4Y_0)>3$. Joint normalization gives $M=1$, and the unit diagonal costs at most one, so the slit packet assumption holds with 3 in place of $m^2$. Apply the theorem with its original $\tau=mb^2$ and $\eta=71\sqrt b+(17+\log(\tau)/2)/\tau$ in contour notation. The [directed check](shear.py) at $m=10^{24}$ gives the stated gain, which increases with dimension.
