# Product packets and density from $n=2\cdot10^{12}$

For every integer $n=2m\ge 2\cdot10^{12}$ the unrestricted packing density satisfies
$$
 -\frac{\log_2\Delta_n}{n}\ge\frac12\log_2(2\pi/e)+\frac{(1-\eta)b}{2\log 2}.
$$
The parameters are
$$
 b=\frac{\pi c}{2\cosh^2(\pi Y_0)},\quad
 \tau=mb^2,\qquad
 \eta=3.65\sqrt b+112b+\frac{3.35+\tfrac12\log\tau}{\tau}.
$$
The stronger choice uses $Y_0=2.17363$, $c=.31354298$. The alternative using only classical spherical codes uses $Y_0=2.18727$, $c=.31368981$. The table gives **lower bounds on the added bit rate**, rounded down, valid from the indicated dimension onward since $\eta$ decreases with $m$.

| Minimum $n$ | Two additional caps | Classical only |
|---:|---:|---:|
| $2\cdot10^{12}$ | $3.4642\cdot10^{-7}$ | $1.2418\cdot10^{-7}$ |
| $4\cdot10^{12}$ | $9.4654\cdot10^{-7}$ | $7.6318\cdot10^{-7}$ |
| $2\cdot10^{13}$ | $1.48814\cdot10^{-6}$ | $1.34136\cdot10^{-6}$ |
| $2\cdot10^{14}$ | $1.63470\cdot10^{-6}$ | $1.49835\cdot10^{-6}$ |
| $2\cdot10^{15}$ | $1.65259\cdot10^{-6}$ | $1.51758\cdot10^{-6}$ |
| $2\cdot10^{16}$ | $1.65471\cdot10^{-6}$ | $1.51985\cdot10^{-6}$ |

For both choices the finite Gaussian operator estimate also holds. Put $q_0=(2/\pi)(1-(1-\eta)b)$. For any finite family $X_i\in\mathbb R^n$ separated by $r>0$, any real weights $u_i$ and $t>0$,
$$
 \sum_{i\ne j}u_i u_j e^{-\pi t\|X_i-X_j\|^2}
 \le \left(\frac{m q_0}{\pi r^2 t}\right)^m\sum_i u_i^2 .
$$

## Proof route

Use the [improved crossing theorem](crossing.md) and its [polynomial envelope](envelope.md). The [harmonic bank](../a41/optimal.md) applies at both heights. The [independent quadrature](bank.py) gives
$$
 \begin{array}{c|c|c}
 Y_0& c_*\text{ lower bound}&\Im Z/\Re Z\text{ lower bound}\cr
 2.17363 &.313542981638&2.070003814842\cr
 2.18727 &.313689816353&2.084005165009
 \end{array}
$$
where $Z=Z(1/2+iY_0)$. The ratio increases at greater heights. In both cases $m b^2\ge4.45$ and $q_0>.6366$. It remains to justify the [product packet theorem](../a37/product.md) at the smaller $m$. In its notation this gives $|z-i|^m\|A_z\|_{2\to2}\le10^4M$ throughout the required unit-circle arc. Joint normalization of the finite set gives $M=1$, and the diagonal costs at most 1 since $|z-i|<1$. Thus the right side in the packet hypothesis of the crossing theorem may be taken to be $10^4+1<m^2$. The conclusions follow.

## Extending the product packet

We use the same sixteen factors and coefficients as in [a37](../a37/model.py). All changes to the estimates are checked by [product.py](product.py). It calls the interval functions of [positive.py](../a37/positive.py) and [angular.py](../a37/angular.py) with the rounding intervals enlarged to cover $0\le \nu_j-c_j\le10^{-12}$. Here $\nu_j=\lceil c_jm\rceil/m$ and $\alpha=\lfloor .999999m\rfloor/m$ remains between $.999998$ and $.999999$. The real-axis and angular constraints (1) of a37 persist with all constants unchanged. The two Fourier circles, their short and long radial exponents, the cap sizes needed and the two ratio thresholds are unchanged.

### Coefficient positivity

At the positive coefficient saddle write $A=\alpha-rJ'(r)$ as in [the coefficient proof](../a37/product.md#coefficient-positivity), $U$ for the normalized integrand, and $f=m^{-1}\log U$ near zero. We retain $|U(\theta)|\le e^{-.009 m(1-\cos\theta)}$ and $f(0)=f'(0)=0$. For $w=r e^{i\theta}$ and $\zeta=a_j\pm i b_j$ put $p_\zeta=w/(w-\zeta)$. At zero its modulus is at most $d_j=\sqrt{1+(a_j/b_j)^2}<16$. For real $|\theta|\le100/\sqrt m\le10^{-4}$ it is at most $D_j=d_j/(1-10^{-4}d_j)$ by the triangle inequality. From $p_\zeta'=ip_\zeta(1-p_\zeta)$ we get
$$
 |f''|\le 2+\sum_j2\nu_j D_j(1+D_j)<10,\qquad
 |f'''|\le 2+\sum_j2\nu_j D_j(1+D_j)(1+2D_j)<77 .
$$

We also bound the real curvature at zero by substituting the saddle equation into the second derivative,
$$
 -f''(0)=A+\sum_j 2\nu_j\Re(p_\zeta(0)-p_\zeta(0)^2)
 =\alpha-\sum_j2\nu_j\Re(p_\zeta(0)^2)>.15 ,
$$
taking the root with positive imaginary part. The script certifies the last inequality for every $r\ge0$ by 2048 equal intervals in $t=r/(1+r)$, using
$$
 \Re(p_\zeta(0)^2)=t^2\frac{(t-a_j(1-t))^2-b_j^2(1-t)^2}
 {((t-a_j(1-t))^2+b_j^2(1-t)^2)^2}.
$$

Thus with $v=\sqrt m\,\theta$ we have $|U|\le e^{-.07v^2}$ on $|v|\le100$ by $.15-77\cdot10^{-4}>.14$. For $|v|\le48$ the phase has absolute value at most $77|v|^3/(6\sqrt m)<\pi/2$. For $|v|\le.25$ the real part exceeds $e^{-10/32}\cos(.001)>.72$. On $48\le |v|\le100$ and $100\le|v|\le\pi\sqrt m$ the integrals of the modulus with respect to $dv$ are below $.001$ each, using respectively $e^{-.07v^2}$ and $e^{-.0018v^2}$. Consequently the normalized integral with respect to $d\theta/(2\pi)$ is at least $.05/\sqrt m$. Since $.05e^{-14}>10^{-10}$ this proves the required coefficient bound (2) of a37 by its Stirling estimate.

The gamma quotient lower bound $e^{mH(\alpha)}/(5\sqrt m)$ and the reciprocal integral bound $10^{13}$ follow as in the original proof. In particular $(1-\alpha^2)^{-1/2}e^{1/(6m(1-\alpha))}<1000$. The radial polynomial factors together with the contour and packet factors cost less than $10^9m^5<e^{10^{-7}m}$ by the same partial summation, since the finite cap intervals have $\kappa<2$ at the threshold. This leaves both the short and long estimates in the operator proof, including the factor two for the off-center circle. The [packet identities and operator argument](../a37/product.md#operator-bound-and-replay) apply unchanged.

### Finite caps

Use [the finite cap proof](../a51/README.md#classical-codes-at-four-angles) with $N=2m+1$ and $\epsilon=10^{-9}$. For the four classical rows retain $w=30000$ and take
$$
 a=((1-u^2)^{-1/2}-1)/2+3\cdot10^{-8},\qquad t_0=a-1.6\cdot10^{-8}.
$$
Here $(w+2)/N<1.6\cdot10^{-8}$ and the four checks of $2(1-5/w^2)\sqrt{t_0(1+t_0)}/(1+2a)>u+\epsilon$ and $2H(a)+\epsilon<1+\log R+e$ pass. Also $1+\log(w/\epsilon)<m\epsilon$. This gives the entire cap input for $D_0=2.084$.

For $D_0=2.070$ use the first three classical rows and [the two other caps](../a51/README.md#the-two-additional-caps), keeping the same squared radii $.65,.75$, errors $.00241,.00036$, and scale $.6366/.6366197$. In the one-row and three-row grids of [the orthogonal-group proof](../a26/three.md) take $w=10000$ and use the same row parameters as in a51 except for $a_1=.13959348$ on the three-row grid. Take the normalized difference error $1.001\cdot10^{-8}>(2w+10)/N$. All the row gaps, positive residue factors and lower bounds on the smallest rows in a51 hold with this error. The same product sine test gives spectral excess above $7.92\cdot10^{-8}$ and $8.28\cdot10^{-8}$ respectively. The entropy slacks after including the scale change and $\epsilon$ exceed $3.77\cdot10^{-6}$ and $6.69\cdot10^{-7}$. The finite dimension prefactor $10^{80}N^3$ remains below $e^{m\epsilon}$. Thus the same two radial estimates apply in all dimensions under consideration.

## Replay

From the repository root, with python-flint for the product script,

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for check in envelope crossing product bank
do
    taskset -c 16 venv/bin/python -B sprint/a55/$check.py
done
```
