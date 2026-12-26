# Two signed kernels and a three-count radial bound

The density of any congruent ball packing in dimension seven is strictly below **0.316152116578308**, using the same [external inputs](README.md) including [the exterior fraction of 915 millionths](../../a39/README.md). The volume gain is **1025 millionths**. Run

~~~sh
venv/bin/python sprint/a45/d7/nested_verify.py
~~~

The [verification log](nested_verify.log) includes all new tests. The proof uses the pinned [Hesse data](README.md#certificate-attribution) under their stated license. The argument below generalizes the [signed calculation](SIGNED.md) and retains the [first-shell pair correction](PAIRS.md).

## Two simultaneous corrections

Write $n_l=|I_l|$ as before and assume $132\le n_2\le185$. For triples of largest shell $s$, use the remaining prices and the pair correction to replace $\tau_s$ by
$$
 \tau''_s=\tau_s+
 \frac{M}{183}(229\gamma_2+35[s\le1]\gamma_1)\sum_{u=x,y,z}(u-1/2)_+
 +\frac{[s=0]}{142}\sum_{u=x,y,z}q(u).
$$
Indeed $414-n_2\ge229$, $220-n_1\ge35$, and a pair lies in at most 183 triples, or 142 triples restricted to the first shell.

Use two signed kernels indexed by $b=0,2$ with data [nested0.json](nested0.json) and [nested2.json](nested2.json). Use the same polynomial definitions, bases and coefficient scaling as in [the signed proof](SIGNED.md). Each kernel acts on $I_b$, giving $W_b,f_b,a_b$ and coefficients $f_{bl},g_{bl}$ in that notation. Set $m_b$ equal to the corresponding file's count parameter, $129$ and $136$ respectively. Take $e_0=\mu_0$ and $e_2=\mu_2-0.000025$. The new angular check is
$$
 \sum_{\substack{b\in\{0,2\}\\b\ge s}}
 \left(W_b(x,y,z)+\frac{\sum_{u=x,y,z}a_b(u)}{m_b-2}+e_b\right)
 \le \tau''_s+\alpha_s ,
 \qquad(\alpha_0,\alpha_1,\alpha_2)=(0,0.00035,0.00120).
$$
The verifier puts all the terms of this correction on the same side as $U$ in the triple test. It subtracts a dummy constant $0.001$ there and compares against $-0.001$, so it cancels exactly. It uses [the extended overlap bounds](ENVELOPE.md#other-shells) and degree 12 on each axis.

## Matrix sums and counts

For $b=0,2$ and $n=n_b\ge2$ write $J_b=(n-2)/(m_b-2)$ and $h_{bl}=(J_b-1)f_{bl}+J_b g_{bl}$ for $1\le l\le12$. Take $v_b$ equal to the indicator of the constant basis positions for the shells in $I_b$. For the radial tests use the fractions $\lambda_0=1/10$ and $\lambda_2=9/10$. The verifier checks
$$
 M\lambda_b A_l + h_{bl} v_bv_b^\top\succ0
$$
at $n_0=2,144$ for $b=0$, and at $n_2=132,185$ for $b=2$. By affinity and addition, both corrections are allowed simultaneously. On the angular side, the two corrections affect different families $B_{bj}$ of Hesse kernels. The degree-zero blocks are themselves positive definite, leaving the original anchor lower bounds. For each degree $1\le j\le6$ we verify that the transformed block plus $M B_{bj}$ is positive definite, using zero padding of the transformed block in the remaining Legendre coordinates. All other degrees remain unchanged.

Thus the signed sums for the two kernels are both absorbed with the same argument as before. The correction at count $n_b=n$ contributes
$$
 G_b(n)=e_b\binom n3
    -n\left(f_b(1)/6+\sum_{l=1}^{12}h_{bl}/2\right)
    +\binom n2(J_b-1)f_{b0}.
$$
For $n_0=0$ or $1$ discard the first signed kernel altogether, since it is absent from every triple. Its radial matrix fraction remains positive without using any correction. Put $G_0(0)=G_0(1)=0$.

Summing $\alpha_s$ by largest shell and subtracting the total yields three independent count functions
$$
 F_0(n)=G_0(n)+\alpha_1\binom n3,\qquad
 F_1(n)=(\alpha_2-\alpha_1)\binom n3,\qquad
 F_2(n)=G_2(n)-\alpha_2\binom n3 .
$$

## The linear lower bound

The [verifier](nested_verify.py) uses a new radial column $c$ with slopes
$$
 b_0=1.05491917,\qquad b_1=7.745625,\qquad b_2=11.29765209 .
$$
The original radial tangent test verifies
$$
 M(c^\top\phi(d)-D_s(d))+\sum_{l=s}^2(w_l+b_l)\ge0
$$
on shell $s$. Thus the gain is bounded below by
$$
 C+\sum_{l=0}^2\min_n(F_l(n)-b_l n),
$$
using separately $0\le n\le144$, $0\le n\le185$ and $132\le n\le185$. The intercept exceeds $2761.876$ and the three minima occur at $130,136,136$. The result exceeds $1025.61$.

For $n_2\le131$ the previous low-count argument gives more than $1228$. For $n_2\ge186$ the uniform triple test gives $0.00108\binom{186}3>1139$. This proves the claimed improvement for all counts. Substitute $0.001025$ in the [density quadratic](README.md#4-assembly-and-density).
