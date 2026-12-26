# Both product packets down to dimension $10^{11}$

The [a37 product packet](../../a37/product.md) at $D_0=2.070$ with two additional caps or $D_0=2.084$ with classical caps alone holds for every integer $n=2m\ge10^{11}$ with the same operator constant $10^4M$. The [two-sided extension](../../lead/spectral/packet.md) also holds throughout this range. Here are all changes to [the audited proof](../product/README.md). [packet.py](packet.py) uses the independent integer bounds of that audit and [packet.log](packet.log) gives results.

For the product, use $[c_j,c_j+1/(5\cdot10^{10})]$ for every rounded weight, and $\alpha\in[.999998,.999999]$ unchanged. The real and angular inequalities of a37 persist, as do the Fourier circle exponents for the original error table. The new finite cap errors are specified below.

As in [a55](../../a55/product.md#coefficient-positivity), $-f''(0)>.15$ using the real-part formula for $p_\zeta(0)^2$. The new script bounds this in 60 adaptive intervals. The root estimates now use
$$
 D_j=\frac{d_j}{1-100d_j/\sqrt{5\cdot10^{10}}},\qquad d_j=\sqrt{1+(a_j/b_j)^2}.
$$
Thus $|f''|<10$ and $|f'''|<78$ for $|\theta|\le100/\sqrt m$. In this range the real second derivative is below $-.114$ by $.15-78\cdot100/\sqrt m>.114$. For $v=\sqrt m\theta$, $|U|\le e^{-.057v^2}$ here. The phase has modulus at most $78|v|^3/(6\sqrt m)<\pi/2$ for $|v|\le25$, below $.001$ on $|v|\le.25$. The real part there exceeds $.72$. The two absolute tail integrals over $25\le|v|\le100$ and $100\le|v|\le\pi\sqrt m$ remain below $.001$ each using respectively $e^{-.057v^2}$ and $e^{-.0018v^2}$. The normalized coefficient lower bound $.05/\sqrt m$ of a55 therefore persists. This proves a37's coefficient inequality. Both gamma bounds still hold by substitution at the new endpoint.

For the code proofs in [a51](../../a51/README.md) set $N=2m+1$ and $\epsilon=6\cdot10^{-9}$. Retain all four classical radii and errors. Use the same Gegenbauer proof with $w=10000$,
$$
 a=\tfrac12((1-u^2)^{-1/2}-1)+2\cdot10^{-7},
 \qquad t_0=a-1.01\cdot10^{-7}.
$$
The floor loss is covered since $(w+2)/N<1.01\cdot10^{-7}$. The script checks $2(1-5/w^2)\sqrt{t_0(1+t_0)}/(1+2a)>u+\epsilon$, $2H(a)+\epsilon<1+\log R+e$ in each row, and $1+\log(w/\epsilon)<m\epsilon$.

For the two additional orthogonal-group caps keep the same vectors and rescaling of a51 with the following replacements.

| $R$ | Error $e$ | First row $a_1$ |
|---:|---:|---:|
| .65 | .00242 | .092682388 |
| .75 | .00037 | .13959548 |

Use $w=3000$, $\eta=6.02\cdot10^{-8}>(2w+10)/N$. This $\eta$ covers the total scaled difference error for either oriented edge on the full grid. The smallest denominator row still exceeds $5\cdot10^{-7}$ after division by $N$ and the interlacing gaps all exceed three. The spectral excesses are above $1.77\cdot10^{-6}$ and $1.002\cdot10^{-6}$ respectively. The entropy slacks before subtracting $\epsilon$ exceed $8.83\cdot10^{-6}$ and $2.27\cdot10^{-6}$. The prefactor $10^{80}N^3$ is below $e^{m\epsilon}$ since its log is below 261 at the initial endpoint and increases more slowly. This verifies the two adjusted cap bounds.

Each altered error is only $10^{-5}$ greater than the original. Thus the original long Fourier exponents below $-.0002$ become at worst $-.00019$, since each cost uses only one row. The short estimate is unaffected. The polynomial prefactors still satisfy $10^9m^5<e^{10^{-7}m}$, giving the same operator constant. As in [the detour audit](audit.md#detours), the off-unit-circle comparison reduces the entire translated radial sum to its value at the base parameters, so all of the required two-sided packet estimates hold.
