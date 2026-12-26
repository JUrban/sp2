# Four-point sheared packets down to ratio 2.40058

The [sheared-packet theorem](shear.md) has the following stronger variant. Suppose $m=n/2\ge10^{24}$, $q=\pi r^2/m$ for minimum separation $r$, and $M\ge1$ controls the real Gaussian operators as in that proof. Then
$$
 |z-i|^m\|A_z\|_{2\to2}\le3M
 \qquad(a,b>0,\quad z=a+ib,\quad a^2+b^2=1)
$$
under either row of this table. The height $Y_0$ guarantees the indicated lower bound on $D=b/a$ for $z=Z(1/2+iY)$ and all $Y\ge Y_0$.

| lower bound $g$ on $q$ | lower bound $D_0$ on $D$ | $Y_0$ |
|---|---|---|
| $.6366195$ | $2.40058$ | $2.49545$ |
| $.6366$ | $2.40065$ | $2.49552$ |

This is a packet result. Using these heights in the existing slit proof would require a separate extension of its contour estimates.

## The sheared overlap and choice of corner

Use $p=1$ in the [shear](shear.md) and put
$$
 C=(D-1)/2,\qquad \ell=\sqrt{1+D^2}-D,\qquad
 h=(D+\sqrt{1+D^2}-1)/4,\qquad
 \kappa=\sqrt{1+D^2}/2 .
$$
Here $h=C+(1+\ell)/4$ and $\kappa=h+(1+\ell)/4$. Work in the scaled norm $|x|^2=(\pi/m)\|x\|^2$. The absolute sum bounding $\|H\|^2$ is
$$
 \sum_{ijkl}|u_i u_j u_k u_l|e^{-mE},\qquad
 E=h|G|^2+|A|^2+\ell|B|^2
$$
where $P=X_i-X_j$, $V=X_i-X_k$, $G=X_i-X_j-X_k+X_l$, $A=P-G/2$, $B=V-G/2$. We use the uniform bounds for arbitrary centers $p_0$
$$
 \sum_{|X_i-p_0|^2\le.5}K_C(X_i-p_0)\le2,\qquad
 \sum_{|X_i-p_0|^2\ge.29}K_\kappa(X_i-p_0)\le2(h/\kappa)^m.
 \tag{1}
$$
On $|G|^2\le.5$, the usual Schur estimate with the first bound of (1) costs $8M^2\ell^{-m}\|u\|_4^4$. Indeed replace the geometric mean of $K_1(P)$ and $K_1(P-G)$ by the arithmetic mean, use symmetry, and for fixed $i,j$ sum the remaining $k,l$ kernel at $C$ against the two coefficient vectors, as in the shear proof.

On $|G|^2>.5$ replace $|u_i u_j u_k u_l|$ by the arithmetic mean of $|u_j u_k|^2$ and $|u_i u_l|^2$. Their contributions agree by a row flip. Retain the former. **The two unweighted corners alone suffice.** The half-gradients at those corners are
$$
 q_i=hG+(A+\ell B)/2,\qquad q_l=hG-(A+\ell B)/2.
$$
At least one has squared norm at least $h^2|G|^2$. Exchanging $i,l$ and $j,k$ simultaneously preserves all remaining factors. Thus at a cost of two we may assume $|q_l/\kappa|^2\ge.5(h/\kappa)^2>.29$, since $h/\kappa$ increases for $D\ge2.4$ and equals $1/1.3$ at $2.4$.

Complete the square as in [Astra 26](../a26/README.md#2-packet-identity-and-triangle-estimate):
$$
 E=U+|q_l|^2/\kappa,\qquad
 U=|P|^2+\ell|V|^2-\frac{|P+\ell V|^2}{4\kappa}.
$$
For fixed $i,j,k$, $q_l/\kappa$ is a translate of $X_l$. Sum by (1). In path differences $(-P,V)$ the matrix of $U$ is positive definite with determinant $\ell h/\kappa$ and bounded above by $\operatorname{diag}(1,\ell)$. The path estimate (3) of [the five-point proof](../a14/duplicate.md#two-tools) with endpoint vectors $(|u_j|^2)_j$ and $(|u_k|^2)_k$ gives
$$
 \sum_{ijk}|u_j u_k|^2 e^{-mU}\le4M^2(\ell h/\kappa)^{-m}\|u\|_4^4.
$$
The proof is identical, multiplying the two translated operators between the stated vectors. Hence the long part costs at most $16M^2\ell^{-m}\|u\|_4^4$. The combined squared norm has coefficient 24, giving $48^{1/4} M^{3/4}<3M$ by the same mixed product and spectral radius argument as before.

## Finite radial inputs

The [replay](shear.py) checks (1) as follows. There is at most one point of squared radius at most $.15$. Write $B(R)$ for the classical rate in [the finite spherical estimate](../a15/radial.md) evaluated with cosine $\max(0,1-.3183/R)$. On five intervals $[l,R]$ covering $[.15,.51]$ the check gives $B(R)<.7l-.001$. This proves the short estimate with $C\ge.7$.

For the long estimate it suffices to take $D=D_0$ because both $\kappa$ and $h/\kappa=(1+(D-1)/\sqrt{1+D^2})/2$ increase. In this paragraph and the cap computation $\kappa,h$ are at $D_0$. On seven intervals covering $[.225,.54]$ the same rate obeys $B(R)<1.3l-.2625$. On 44 intervals covering $[.54,.71]$ use the [one-row count](../a14/one_row.md#shell-rate), replacing its cosine by $s=1-.3183/R$. The script verifies the edge inequality at every upper endpoint and the estimate $2H(\alpha)-2H(.005)<1.3l-.2625$ there in that note's notation. A common error $10^{-7}$ suffices in both bounds. As $\log(\kappa/h)\le\log(1.3)<.26237$, this part costs at most $(h/\kappa)^m$.

For larger radii use [the three-row cap bound](../a26/three.md#3-four-finite-codes) with the following replacement constants, $q_*=.6366197$ and $\gamma=\log(q_*/g)$. For clarity the exact triples $a,b$ appear in the array `caps` at the start of [shear.py](shear.py).

| $R$ | $\delta$ |
|---|---|
| $.71$ | $.00055$ |
| $.75$ | $.00033$ |
| $.76$ | $.00029$ |
| $.765$ | $.000272$ |

The grid width remains $10^5$. The script checks $a_1<.25$, $b_3>10^{-6}+10^{-14}$, the interlacing gaps and $b_i-2b_{i+1}>10^{-14}$. It substitutes the triples into the scaled eigenvalue products of that proof, subtracting $10^{-14}$ in the numerator factors and adding $10^{-14}$ in the denominator factors as there. The spectral margin above $1-q_* /(2R)$ exceeds $10^{-9}$, and $2\sum_i(H(a_i)-H(b_i))+10^{-9}<1+\log R+\delta$ at every row. Thus its dimension and trace arguments and cap averaging give
$$
 N_{p_0}(v)\le4m e^{m(1+\delta+\gamma)}v^m\quad(v\ge Rg/q_*),
$$
where $N_{p_0}(v)$ counts centers of squared radius at most $v$.

Use the consecutive intervals starting at $Rg/q_*$, the last extending to infinity. These cover $[.71,\infty)$. Put $I(z)=z-1-\log z$. On a bounded interval with next tabulated radius $R'$, $\kappa v\le1.30031R'<1$. The checks give $\delta-I(1.30031R')<.000277$. The last row has $\delta<.000277$. Consequently the integrated Gaussian sum over all four intervals is at most
$$
 100m^2\kappa^{-m} e^{m(\gamma+.000277)}
 \le(h/\kappa)^m
$$
using $\log h>\gamma+.000277+10^{-7}$ and $\log(100m^2)<10^{-7}m$. Here we used the endpoint term and integral on bounded intervals and the full Gaussian integral bound on the final interval exactly as in [the cap argument](../a26/three.md#4-inserting-the-caps). This proves (1).

The [output](shear.log) includes both midline checks. Run from the repository root with

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 10 venv/bin/python -B sprint/a33/shear.py
```

## Extension outside the unit circle

With the same $D_0,g$ as in either row, let $z=a+ib$, $a,b>0$, $D=b/a\ge D_0$ and $1\le\rho=|z|\le D$. Then
$$
 [2(\rho-b)]^{m/2}\|A_z\|_{2\to2}\le3M .
$$
Apply the [shear identity](shear.md) to $\sqrt\rho X_i$ at $z/\rho$ with $p=\rho$. Return to the original coordinates before using the real bounds. The $F$ estimate is unchanged using $\rho/\ell$ instead of $1/\ell$. In $H$ we have prefactor $\rho^{-m}$, $t=1$, and in place of $\ell,C,h,\kappa$ use
$$
 L=\rho\ell,\quad C'=\frac{2\rho D-\rho^2-1}4,\quad
 h'=\frac{\rho(D+R-\rho)}4,\quad \kappa'=\frac{\rho R}2,
 \qquad R=\sqrt{1+D^2}.
$$
Here $L\le1$, and $C'\ge C$ because $\rho\le D$. If $\rho\ge1.53$ then $C'\ge1$ by substitution of $D=2.4,\rho=1.53$ and monotonicity on the permitted range. Use the original two-copy operator estimate in this case.

For $1\le\rho\le1.53$ use the same short and long arguments with $.51$ replacing $.5$, and $.225$ replacing $.29$. Indeed,
$$
 .51(h'/\kappa')^2\ge .51\left(\frac{5-1.53}{5.2}\right)^2>.225,
$$
since $h'/\kappa'=(1+(D-\rho)/R)/2$ increases with $D$. The short bound at $.51$ and the long bound from $.225$ at $\rho=1$ were verified above. For fixed $D$ and squared radius $y\ge.225$ the derivative with respect to $\rho$ of $\log(\kappa'/h')-\kappa' y$ is
$$
 \frac1{D+R-\rho}-\frac{R y}2\le\frac1{5-1.53}-1.3\cdot.225<0.
$$
This proves the required long bound termwise from its value at $\rho=1$. The triangle determinant is now $Lh'/\kappa'$, so in both cases
$$
 \|H\|^2\le24M^2(\rho^2\ell)^{-m}\|u\|_4^4.
$$
The mixed product has factor $(2a/\rho)^m$ and $a\ell=\rho-b$. The claimed result follows as before.
