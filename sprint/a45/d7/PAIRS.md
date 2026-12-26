# A pair correction on the first shell in dimension seven

With the hypotheses and external inputs of [the signed proof](SIGNED.md), this increases the local gain to **875 millionths** and reduces the unrestricted density endpoint to **0.316155283514309**. Run

~~~sh
venv/bin/python sprint/a45/d7/pairs_verify.py
~~~

The [replay](pairs_verify.log) verifies the new pair prices, all matrix and triple tests, the radial tangents and the resulting density. This uses the same [Hesse certificate](README.md#certificate-attribution).

## The extra price

Take two first-shell neighbors, with lengths $d,e$ and angular cosine $u\le0.05$. Then
$$
 d^2+e^2-2deu\ge 8(1-0.05)>2.546^2,
$$
so Hesse's transfer $H_x$ for this pair vanishes. The double intersection is nonnegative. The residual improvement in Hesse's pair inequality, after its full price payment, is therefore at least
$$
 -M\big(P_0(d,e,u)+142\gamma_* H_0(u)\big).
$$
Here $P_0$ includes all nested and localized terms as in [the source](https://github.com/janahesse580-star/sphere-packing-7d/blob/cdcbd96729f96af0f2a95ff294624ad380a4825d/paper/energies.tex). The other prices vanish for these cosines. We show this last lower bound dominates a piecewise polynomial $q(u)$.

Use [pair_price.json](pair_price.json) on the six intervals with endpoints
$$
 -1,\quad-0.60,\quad-0.40,\quad-0.10,\quad-0.04,\quad0,\quad0.05.
$$
The rows give first-kind Chebyshev coefficients at the variable affinely scaled to $[-1,1]$. Divide by $10^9$ and multiply by the corresponding factor in $(0.9,1,1,1,0.6,1)$. Above $0.05$ set $q=0$. Either adjacent formula can be selected consistently at an endpoint, including $0.05$. The coefficients were fitted by linear programming on samples.

[qcheck.py](qcheck.py) evaluates the pair expression as follows. Use [common.py](common.py) for the radial columns and nested pair polynomials. Write $V=V_*(u)$ for Hesse's localized column and $v$ for the augmentation column of the first localized matrix. The localized term is
$$
 \frac13\left(2v^\top V+\sum_{j=0}^6(1-u^2)^j V^\top M_j V\right),
$$
using only the leading seven rows and columns. Form $B$, the matrix of Bernstein coefficients of $\phi$ over the entire first shell, of degree three. Then the bivariate net of radial degree $l$ in the angular expansion is $B A_l B^\top$. Combining the angular polynomials and the terms independent of $d,e$ gives a tensor net of degrees $(3,3,20)$ for
$$
 M(P_0(d,e,u)+142\gamma_*H_0(u))+q(u).
$$
Round upward at scale $10^8$. Its initial coefficient magnitudes are checked below $2^{41}$, so degree-20 midpoint subdivision and rounding stay below $2^{62}$ in absolute value. Bisecting along the axis of largest adjacent coefficient difference, the verifier proves nonpositivity.

## Triple and radial verifications

Increase $\tau'_0(x,y,z)$ from [the signed proof](SIGNED.md) by
$$
 (q(x)+q(y)+q(z))/142 .
$$
Each such pair appears $n_0-2\le142$ times. When $q$ is negative this term is allowed by the original nonnegative pair slack. Otherwise the new bound pays it. This uses the price residual after all $N_l-2$ payments, leaving the other signed-proof adjustment untouched.

Use [pair_kernel.json](pair_kernel.json) in place of the first signed kernel file, with the same scaling, shell range, matrix tests, tolerance and triple proof. The verifier subtracts the additional pair polynomials from the modified $U$ on the appropriate initial boxes. Separately it verifies the uniform bound $\tau_s\ge0.00108$ with the [improved overlap estimates](ENVELOPE.md). Use one extra radial tangent at slope 15 in [linear.py](linear.py).

* For $n\le131$ the gain $C_{200}-200n+0.00108\binom n3$ exceeds 1228.
* For $132\le n\le170$ the gain $\max_{b\in\{15,20,200\}}(C_b-bn)+F(n)$ exceeds 876.
* For $n\ge171$ the uniform triple contribution alone exceeds 884.

This yields the claimed gain and endpoint by the same assembly.
