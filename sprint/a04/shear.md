# The sheared packet at ratio 2.4156

Combining [Astra 33's sheared identity](../a33/shear.md), [the angular triangle estimate](angle.md), and the classical radial bound, for $n=2m\ge 2\cdot10^{24}$ we obtain
$$
 |z-i|^m |u^*A_z u|\le m^2 M\|u\|_2^2,
 \qquad |z|=1,\quad a,b>0,\quad D=b/a\ge2.4156 .
$$
Here $u$ is nonnegative, $q\ge .6366$, $M$ is the usual Gaussian comparison factor and $z=a+ib$. This supplies the unit-circle input down to $Y_0=2.5151$ by $Y_0-1/(4Y_0)>2.4156$. Such a low slit requires separate contour estimates. No contour extension is assumed in the packet statement.

## Radial estimates

Take $p=1$ in the [shear](../a33/shear.md). Let $\ell=1/(D+\sqrt{1+D^2})$, $t=1$,
$$
 C=(D-1)/2,\quad h=(2D-1+\ell)/4,\quad
 \kappa=h+(1+\ell)/4.
$$
Both $h$ and $\kappa$ increase and $\kappa/h$ decreases since $-1<\ell'<0$. At the lower endpoint $D=2.4156$, $\log h>.007451$ and $\kappa/h<1.3$. Use the scaled norm $|v|_*^2=\pi\|v\|^2/m$. For any center $p_0$, writing $L_j=|X_j-p_0|_*^2$, we have
$$
 \sum_{L_j\le.50} e^{-m C L_j}\le2,\qquad
 \sum_{L_j\ge.29} e^{-m\kappa L_j}\le2(h/\kappa)^m . \tag{1}
$$
Indeed use [the finite spherical bound](../a15/radial.md) with $B(L)$ as in [Astra 26](../a26/README.md#1-two-radial-bounds). By [shear.py](shear.py) each interval $[l,L]$ on the mesh of size $.0001$ in $[.15,.50]$ has $B(L)<Cl-.0001$. At most one center has energy below $.15$ by the separation. On $[.29,.583]$ the same mesh gives $B(L)<\kappa l-\log(\kappa/h)-.001$. The finite error $10^{-7}$ and the mesh sizes fit in both margins. Finally $B(.583)+10^{-7}<1+\log(.583)+.00745$. The elementary cap averaging and Gaussian integration from [Astra 26, (5)](../a26/README.md#1-two-radial-bounds) bound the tail from $.583$ by
$$
 4m(2m+2) e^{.00745m}\kappa^{-m}<(h/\kappa)^m .
$$
This proves (1).

## Choosing the corner before summation

Use unweighted packet norms on an arbitrary subset of size $N$. After absolute values the sheared $H$ norm is bounded by the sum of $e^{-mE}$ with
$$
 E=C|G|_*^2+\tfrac12(|P|_*^2+|G-P|_*^2)+\tfrac\ell2(|V|_*^2+|G-V|_*^2),
 \quad P=X_i-X_j,\quad V=X_i-X_k,\quad G=X_i-X_j-X_k+X_l.
$$
The short part $|G|_*^2\le.50$ is at most $8M^2 N\ell^{-m}$ by the standard Schur argument in [packets.md](packets.md) at $t=1$, using (1).

For the remaining part, the four row and column flips preserve $E$ and $|G|_*$. With signs chosen so $G$ is unchanged they correspond to the independent choices $P$ or $G-P$ and $V$ or $G-V$. The average of
$$
 R=G-(P+\ell V)/(2\kappa)
$$
over these choices is $(h/\kappa)G$. Hence one choice has $|R|_*^2\ge (h/\kappa)^2|G|_*^2>.50/(1.3)^2>.29$. The whole long sum is bounded by four times its restriction to $|R|_*^2>.29$ using the original orientation. This is the reason for using the unweighted estimate first.

Complete the square as in [Astra 26, (8)](../a26/README.md#2-packet-identity-and-triangle-estimate),
$$
 E=U+\kappa |R|_*^2,\qquad U=|P|_*^2+\ell |V|_*^2-\frac{|P+\ell V|_*^2}{4\kappa}.
$$
The determinant of $U$ is $\ell h/\kappa$. Its parameters in [the triangle lemma](angle.md#an-exact-triangle-bound) are $t'=1-1/(4\kappa)$, $\ell'=\ell-\ell^2/(4\kappa)$ and cross coefficient $\ell/(4\kappa)$. Adding this cross coefficient to either diagonal gives a value at most 1 since $\ell\le1$. For fixed $i,j,k$, $R$ varies by translation of $X_l$. Thus (1) and the triangle bound on the all-ones vector give a total long contribution at most
$$
 4\cdot2(h/\kappa)^m\cdot4 M^2 N (\ell h/\kappa)^{-m}=32 M^2 N\ell^{-m}.
$$
In all, $\|H\|^2\le40M^2N\ell^{-m}$.

## Weights

Apply [the dyadic transfer](weighted.md). For $u_i\in(h_0,2h_0]$ in the $H$ class, each fourfold product of weights is bounded by $16h_0^4$, and $N h_0^4\le\|u_I\|_4^4$. Thus $\|H\|^2\le640M^2\ell^{-m}\|u_I\|_4^4$. The mixed identity and $F$ estimate are unchanged by the shear. Each class pair now costs at most $1280^{1/4}\sqrt2 M<9M$ times the two Euclidean norms. Sum the at most $40m+3$ neighboring shifts and use the unchanged far-class estimate. This fits the claimed $m^2 M$ for the stated dimensions.
