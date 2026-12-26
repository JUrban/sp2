# The sharp derivative for a fixed symmetric slit

This note quantifies how much of the available derivative the [slit tilt](slit.md) uses. The comparison is for the prescribed strip, cuts and boundary data. It does not imply optimality over other contour geometries or packet inequalities.

Let $D,Z$ be the Peng–Wu functions, $Y_0\ge3.7$, $A=\cosh(\pi Y_0)$ and
$$
 L(Y)=\log|Z(1/2+iY)-i|-\Re D(1/2+iY) \quad (Y\ge Y_0).
$$
On the strip $0<\Re w<1$ cut along $\Re w=1/2$, $|\Im w|\ge Y_0$, take any holomorphic $h$ with bounded real part extending continuously in real part to the boundary, analytic near 0, and satisfying
$$
 \Re h(0)=0,\qquad \Re h(iy),\Re h(1+iy)\le0,\qquad
 \Re h(1/2\pm iY)\le L(Y)
$$
on either bank. For $|\theta|<\pi/2$ write $Y(\theta)=\pi^{-1}\operatorname{arcosh}(A/\cos\theta)$. Then the largest possible $\Re h'(0)$ is
$$
 B_*=\frac1A\int_{-\pi/2}^{\pi/2} L(Y(\theta))\cos\theta\,d\theta
 < \frac1{2A^2}. \tag{1}
$$
Quantitatively the elementary function $U$ in the slit proof, with coefficient $c=.318$, has $U'(0)/B_*>.999$. One may increase $c$ to $.31818$ on all $Y_0\ge3.7$, or $.31825$ on $Y_0\ge4.02$.

## Proof

Use the folded coordinate
$$
 v=\sin(\pi w),\qquad j=\frac{v/A}{1+\sqrt{1-(v/A)^2}}.
$$
This takes values in $|j|<1$, $\Re j>0$ on the cut strip. It sends the vertical edges to the imaginary diameter and the banks to $j=e^{i\theta}$ with $\cos\theta=A/\cosh(\pi Y)$, by the algebra in the slit proof. At zero $j'(0)=\pi/(2A)$. Set $k(\theta)=L(Y(\theta))$ on the right semicircle, 0 at the endpoints, and extend to the left semicircle by odd reflection across the imaginary axis. This defines a continuous function since $L(Y)\to0$. Let
$$
 Q(z)=\frac1{2\pi}\int_{-\pi}^{\pi} k(\theta)
 \frac{e^{i\theta}+z}{e^{i\theta}-z}\,d\theta.
$$
The Poisson formula shows that $\Re Q$ extends continuously to $k$ on the circle, vanishes on the imaginary diameter, and is bounded by $\sup|k|$. Thus $Q\circ j$ realizes equality in the prescribed boundary data. Its derivative is the expression in (1), by differentiating at zero and using both symmetries of $k$.

For an arbitrary admissible $h$, $\Re(h-Q\circ j)\le0$ by the maximum principle. For example subtract $\epsilon \Re\cos(\pi(w-1/2)/2)$, which is positive and tends uniformly to infinity on horizontal sections, truncate the strip, and then send $\epsilon\downarrow0$. Taking the derivative along the real axis at 0 proves optimality.

## Comparing the elementary coefficient

The exact integral in the slit proof is
$$
 L(Y)=\int_Y^\infty\frac{2\pi u e^{-\pi u}}{1+e^{-2\pi u}}du
       -\tfrac12\log(1+t^2)+\log(1-2Yt),\qquad t=e^{-\pi Y}.
$$
Hence $L(Y)\le2t/\pi-2Y^2t^2<1/(\pi\cosh(\pi Y))$ using $\log(1-x)\le-x-x^2/2$. This gives the strict upper bound in (1). For a lower bound,
$$
 L(Y)\ge 2t/\pi-(2Y+2/\pi)t^3-t^2/2-2Y^2t^2/(1-2Yt).
$$
In particular for $Y\ge3.7$ the last three terms cost at most $2.05Y^2 t^2$, by dividing through by $Y^2 t^2$ and using monotonicity. Therefore
$$
 L(Y)\cosh(\pi Y)\ge 1/\pi-1.025Y_0^2 e^{-\pi Y_0}.
$$
This exceeds $.31818$ for $Y_0\ge3.7$, and $.31825$ for $Y_0\ge4.02$. With $U=(c/A)j$ we have $U'(0)=\pi c/(2A^2)$ and $\Re U=c/\cosh(\pi Y)$ on the banks, yielding the stated comparison. All local and global bounds needed for $U$ in the slit proof still hold for these increased coefficients, since $A>54000$, $c\le1/\pi$ and both $|U|\le c/A$ and $b=\pi c/(2A^2)$ remain below the same bounds there.
