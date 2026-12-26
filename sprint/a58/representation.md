# Audit of the angular representation calculation

The direct density checks in [check.py](check.py) require only scalar spherical harmonics. This note separately checks the representation argument and the diagnostic recurrence in [a36](../a36/kernels.md).

## Graph input

I used the supplied *Ten Advances*, chapter 2, equations (54), (55), (74), (76)–(81) and the displayed dimension on p. 58, also derived in [a34](../a34/casimir.md). For $n\ge6$ the single stabilizer row $k$ admits precisely ambient rows $i\ge k\ge j\ge0$. The tensors have real forms with no middle-degree splitting. The residual spherical harmonics in $n-2\ge4$ variables also have irreducible complexifications, so a commuting real map on each multiplicity-one summand is scalar.

With doubled offsets $a=2i+n-2$, $b=2j+n-4$, $\mu=2k+n-3$, $\rho=n-4$, write $(u,v)=(a,b)$ or $(b,a)$ according to the moving coordinate. For a unit change of sign $\epsilon=\pm1$ the directed probability from (76) is
$$
 \frac{(u+\epsilon\rho)((u+\epsilon)^2-\mu^2)}
 {2u(u^2-v^2)}.
$$
Expanding the factors gives exactly the directed probabilities in [verify.py](../lead/paths/verify.py). The row sum is one and the forbidden moves have numerator zero. Each coordinate projection gives the multiple of the corresponding Gram kernel specified by (54). The omitted Gram kernel on using *all* four moves has diagonal zero by the row sum. Positivity on every pair implies it vanishes. This justifies exact row elimination even at vertices outside the original support. Every step replacing $(i,j)$ via $(i,j-1)$ increases the first index plus polynomial degree by at most one. Thus $\max(i+j)$ over the original vertices bounds each resulting scalar degree.

Write $D_v$ for ambient dimension, $d$ for stabilizer dimension, $T$ for directed transitions, $P_v$ for fiber kernels. In the normalized solution $w>0$ of $(T_S-sI)w=\mathbf1$ on a finite support, set $w=0$ elsewhere and $K=\sum_v D_v w_v P_v$. Detailed balance gives
$$
 (t-s)K=\sum_v D_v((Tw)_v-sw_v)P_v.
$$
These coefficients are nonnegative, with values $D_v$ on the support. Pairing with $K$ by the Hilbert–Schmidt inner product preserves scalar positive definiteness by the tensor Gram identity. Averaging $\operatorname{tr}(P_v^*P_u)$ over both arguments gives $\delta_{uv}d^2/D_v$ by the intertwining integral. Therefore for $B=\sum_v D_v w_v$, $p=\|K\|^2$, $F=(t-s)p$,
$$
 p(1)=dB^2,\qquad \int F=d^2 B,\qquad
 \int p=d^2\sum_v D_v w_v^2.
$$
In particular the stated lower bound for the mean of $F$ is an equality here. The pilot replay also checks overlap with all three expressions. The actual scalar density calculation uses direct polynomial averages.

## Rotation identities

Residual type $r$ in one-row degree $i$ reduces to invariant type with $N=n+2r$, $I=i-r$, transverse degree $h=k-r$. Factoring out the residual harmonic gives precisely the Laplacian in $N$ variables and changes spherical integration by a constant times the radial factor $|z|^{2r}$. The factor leaves the normalized matrix coefficient unchanged. The sign of the rotation angle is immaterial for a real diagonal matrix coefficient.

Using the notation of [the original computation](../a36/kernels.md), let $m=N-2$, $D_j=2x_j\partial_w-\partial_j$. The forward map is $\sqrt m D_j$ with image measured by the spherical norm of $z_1D_j f$ times $\sqrt m$. Skew adjointness of the coordinate rotations gives
$$
 T_j^*T_i=-m x_j D_i-w D_jD_i.
$$
For the backward map $Z_j$ use the adjoint defined two dimensions lower and set $a=m-2$. In the effective invariant space,
$$
 Z_j^*Z_i=-D_j(a x_i+wD_i)
 = a\delta_{ij}-a x_iD_j-2x_jD_i-wD_jD_i.
$$
This gives the diagonal shift $a$, and the antisymmetric part $Z_2^*Z_1-Z_1^*Z_2=(a-2)L$, compared with $-mL$ forward. The identification of the coefficient space with the raised-dimensional invariant space only rescales its metric by a common constant. The transverse rotation preserves its transverse branch, reducing the *effective* degree by one on the forward map and raising it by one on the adjoint.

The Casimir identities now give the two values $\eta=\lambda,\lambda+N-4$ for the squared lengths and $C_*=C,C+2(N-4)$ for the constants in the sum of squares. Conjugating $Z_2$ by the rotation gives $tZ_2+\sin\theta\,Z_1$. Expanding both products yields
$$
 2t\langle Z_2 v,RZ_2 v\rangle
 = 2\eta p_r -(1-t^2)(C_*p_r+\ddot p_r)
       + t\sin\theta\,\kappa\dot p_r.
$$
Here $\kappa$ is the coefficient of $L$ in the antisymmetric part. Subtracting the forward equality from the backward one gives (2) of [kernels.md](../a36/kernels.md), after cancellation of $2t$ by continuity. The forward identity gives (1) with coefficient $-(N-1)t$ on $p_r'$ in the differential expression. I checked the derivative elimination in [lower.py](../a36/lower.py) using
$$
 (tp_r-(1-t^2)p_r')'=(1+C)p_r-(N-4)t p_r'
          -2\lambda(p_r-tp_{r+1})/(1-t^2).
$$
At residual degree zero the second-order equation determines the Taylor coefficient of degree $j+1$ from the coefficient of degree $j-1$ after division by $1-t^2$. At positive residual degrees the first-order recurrence determines the coefficient of degree $j+1$ from degrees $j,j-1$. These index choices agree with the code.

## Independent derivation of the tridiagonal diagnostic

The auxiliary function `diag` in [kernels.py](../a36/kernels.py) can be justified directly. Fix the effective $N,I$ above and let the transverse index $h$ vary. Set $x=x_1$, $A=1-x^2$, $u=x_2/\sqrt A$, and write $G^m_l$ for normalized Gegenbauer polynomials in dimension $m$. Use the orthogonal invariant basis on the sphere
$$
 v_h=A^{h/2}G^{N+2h}_{I-h}(x)G^{N-1}_h(u),\qquad 0\le h\le I .
$$
For $L=x_1\partial_2-x_2\partial_1$ one has $Lx=-\sqrt A\,u$, $Lu=x(1-u^2)/\sqrt A$. Abbreviate the two polynomial factors by $G,H$. Then
$$
 Lv_h=A^{(h-1)/2}\big(-A G' uH + h xG G^{N-1}_{h-1}(u)\big)
$$
with the second term zero at $h=0$. Expanding $uH$ by the normalized three-term recurrence leaves only branches $h\pm1$. Since $L$ preserves total harmonic degree, these coefficients multiply the corresponding basis vectors. Evaluating the remaining factors at $x=1$ after removing $A^{(h\pm1)/2}$ gives backward coefficient $h$ and forward coefficient
$$
 -\frac{h+N-3}{2h+N-3}
 \frac{(I-h)(I+h+N-2)}{2h+N-1}.
$$
By skew adjointness the squared edge entry in the orthonormal basis is therefore
$$
 z_h=\frac{(I-h)(I+h+N-2)(h+1)(h+N-3)}
 {(2h+N-3)(2h+N-1)} .
$$

Write the upper off-diagonal entries as $\alpha_h=\sqrt{z_h}$ and set $R=e^{\theta L}$, $p_h=R_{hh}$, $f_h=\alpha_h R_{h+1,h}$, $f_{-1}=z_{-1}=0$. Conjugating $L$ by alternating signs negates it, so transposing $R$ negates the adjacent entries. Thus $\dot p_h=f_h+f_{h-1}$. Define $S_0=0$, $S_{h+1}=p_h-S_h$. We obtain $\dot S_{h+1}=f_h$. Differentiating $f_{h-1}$ by $LR$ and $f_h$ by $RL$ cancels the shared entry involving $R_{h+1,h-1}$ and gives
$$
 (\partial_\theta)^2(S_h-S_{h+1})=z_h p_{h+1}-z_{h-1}p_{h-1}.
$$
Since $(\partial_\theta)^2=(1-t^2)\partial_t^2-t\partial_t$ on functions of $t=\cos\theta$, this is exactly the recurrence in the diagnostic, including its initial $p_0=G_I^N$ and the loss of two Taylor coefficients per step.
