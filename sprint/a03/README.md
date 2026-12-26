# Finite weighted bounds at interior Levenshtein angles

For every $97\le n\le4096$ the [table](certificates.csv) gives a strict upper bound for the occupied fraction of **arbitrary** congruent ball packings. Every entry is less than $0.265$ times the exact unweighted endpoint projection bound $B_{n,k_0}$ for the degree $k_0$ in [the earlier table](../../weighted/certificates.csv). For $1054\le n\le4096$ this ratio is less than $1/4$. The [uniform continuation](tail.md) gives a ratio below $1/4$ for every $n\ge4096$ and every $0.060n\le k_0\le0.06125n$.

The improvements over the earlier logarithmic **weighted** bounds range from 8.65% to 18.17% across all 4,000 dimensions (rounding decreases down to hundredths of a percent). Against the best entries in results.csv at commit 59c8f90, 3,878 improve, including every dimension from 228 onward in the table. These are comparisons with specified formulas and files. No claim of priority or exact density is intended.

The changes are a continuous angle parameter, exact first through third inverse-gap moments for both angular families, and a sharper finite integral estimate that uses the curvature on both sides of the largest root. The proof uses the [logarithmic projection argument](../../weighted/README.md) and builds on the [interior-angle asymptotic audit](../../notes/audit-weighted.md). The [limiting angle calculation](limit.md) gives the optimal coefficient within the two adjacent intervals. The exponential rate is unchanged.

## Angular family

Use the notation $\mu,G_j,K_j$ of [§1](../../weighted/README.md). Let $C_j$ be the Gegenbauer polynomial with parameter $n/2$, generating function $(1-2tz+z^2)^{-n/2}$, and $C_{-1}=0$. For $b=0,1$ put
$$
 P_j^{[0]}=K_j=C_j+C_{j-1},\qquad P_j^{[1]}=C_j .
$$
Indeed, the Gegenbauer generating function for the spherical harmonic sums $\sum h_j G_j z^j$ is $(1-z^2)(1-2tz+z^2)^{-n/2}$ by differentiation. Both $P_j$ have nonnegative Gegenbauer coefficients for dimension $n$. For $C_j$ this also follows from the telescoping expansion $\sum_{i\ge0} h_{j-2i}G_{j-2i}$ through the nonnegative indices.

With $b$ fixed, $P_j=P_j^{[b]}$ reproduces evaluation at 1 for degree $\le j$ under $(1+t)^b d\mu$. For $b=1$ the ordinary Gegenbauer recurrence gives
$$
 (1+t)C_j=\frac{j+1}{n+2j}K_{j+1}+\frac{n+j-1}{n+2j}K_j.
$$
Hence $P_j$ is orthogonal to lower degrees for $(1-t)(1+t)^b d\mu$, a Jacobi weight with parameters $((n-1)/2,(n-3)/2+b)$. The leading coefficient of $P_j$ is $\ell_j=2^j(n/2)_j/j!$ with rising factorial. Put $q_j=P_j/\ell_j$.

For $u\ge0$ and $k\ge2$ let
$$
 a=\frac{ku}{n+2k-2},\qquad
 R=P_k+uP_{k-1}=\ell_k(q_k+a q_{k-1}),\qquad
 p(t)=R(t)/(t-s),
$$
where $s$ is the largest root of $R$. The monic recurrence is $q_0=1$, $q_1=t+(1-b)/(n+b)$ and, for $d_j=2j+n-2+b$,
$$
 q_{j+1}=(t+w_j)q_j-z_j q_{j-1},\qquad
 w_j=\frac{(1-b)(n-2+b)}{d_j(d_j+2)},\qquad
 z_j=\frac{j(j+n-2+b)}{d_j^2-b}.
$$
The modification adds $a$ to $w_{k-1}$, so $R$ has simple real roots strictly interlacing those of $q_{k-1}$ by the symmetric tridiagonal matrix representation. In particular $P_i(s)>0$ for all $i<k$. The modified largest root decreases continuously with $a$ by the Rayleigh principle (strictly since a tridiagonal eigenvector has nonzero last entry). For $b=0$ the interval from $u=0$ to $(n+k-2)/k$ runs from the largest root of $K_k$ to that of $C_{k-1}$ by the displayed recurrence for $(1+t)C_{k-1}$. For $b=1$ the interval from 0 to 1 runs from the largest root of $C_k$ to that of $K_k$. These cover both usual Levenshtein intervals.

For the adjacent weight, $p$ is orthogonal to $(t-s)q$ for $\deg q\le k-2$. Thus it is a positive multiple of its degree-$k-1$ reproducing kernel at $s$ (evaluate at $s$). Its expansion in the $P_i$ has positive coefficients. Consequently
$$
 F(t)=(1+t)^b(t-s)p(t)^2=(1+t)^bR(t)p(t)
$$
is positive definite by the Schur product theorem. Reproduction gives $F_0=(1+u)p(1)$ and
$$
 M:=F(1)/F_0=2^b\frac{P_k(1)+uP_{k-1}(1)}{1+u},
 \qquad
 P_j(1)=\binom{n+j-1}j+(1-b)\binom{n+j-2}{j-1}.
$$

## Exact local shape

Set $m=n+b$, $d=2k+m-2$, $\delta=(1-b)/d$, $A=1-s^2$, $B=1-b+ms$, $\lambda=k(k+m-1)$. Write $f=q_k+a q_{k-1}$ and $q=q_{k-1}$. The Jacobi lowering and raising identities in monic normalization are
$$
\begin{aligned}
 (1-t^2)q_k'&=-k(t-\delta)q_k+(d+1)z_k q,\\
 (1-t^2)q'&=(d-k)(t+\delta)q-(d-1)q_k.
\end{aligned}
$$
The first follows directly by substituting the Jacobi lowering relation in the [audit](../../notes/audit-weighted.md) and taking the ratio of leading coefficients. The second follows from the first one degree lower using the recurrence. Thus
$$
 X=Aq'(s)/q(s)=(d-k)(s+\delta)+(d-1)a,\quad
 Y=Af'(s)/q(s)=\frac{k(d-k)(1-\delta^2)}{d-1}+a[k(s-\delta)+X].
$$
Set $e=ad/Y$. The Jacobi equation for the mixture reads
$$
 (1-t^2)f''-(1-b+mt)f'+\lambda f=ad q
$$
because the two eigenvalues differ by $d$. Evaluate and differentiate twice at $s$ to obtain $U_i=p^{(i)}(s)/p(s)$,
$$
\begin{aligned}
 U_1&=(B/A+e)/2,\\
 U_2&=\big[2(B+2s)U_1-(\lambda-m)+eX\big]/(3A),\\
 U_3&=\big[3(B+4s)U_2-2(\lambda-2m-2)U_1
             +e(BX/A-\lambda+d)\big]/(4A).
\end{aligned}
$$
The roots $r$ of $p$ therefore give
$$
 \sum_r(s-r)^{-1}=U_1,\quad
 V=\sum_r(s-r)^{-2}=U_1^2-U_2,\quad
 W=\sum_r(s-r)^{-3}=(U_3-U_1^3+3U_1V)/2.
$$
For
$$
 \psi(t)=\frac{p(t)^2(1+t)^b(1-t^2)^{(n-3)/2}}
               {p(s)^2(1+s)^b A^{(n-3)/2}},
 \qquad L=(\log\psi)'(s)=\frac{1+3s}{A}+e
$$
define $K=V+(n-3)(1+s^2)/(2A^2)$ and $H=K+b/2$. For $0\le z\le s$,
$$
 \psi(s-z)\ge 1-Lz-Hz^2-\tfrac23 Wz^3. \tag{1}
$$
In fact $(1-x)^2e^{2x}\ge1-x^2-2x^3/3$ for $x\ge0$ since the coefficient in degree $j\ge2$ is $2^j(j-1)(j-4)/(4j!)$. Apply this to $x=z/(s-r)$ for each root. The log of the remaining factor is the log of the weight ratio minus $2zU_1$. Its derivative in $z$ at zero is $-L$, and its second derivative is at least $-2(H-V)$ by $0\le s-z\le s$. Use the exponential tangent inequality. The product of nonnegative factors bounded below by $1-b_i$ for $b_i\ge0$ is bounded below by $1-\sum b_i$, even if the latter is negative. This proves (1).

In the opposite direction fix a maximum increment $cD<1-s$. Define
$$
 J=K-\tfrac23 cDW,\qquad P=J-\tfrac12 e^{LcD}\max(L,JcD)^2 .
$$
Here and below exponentials use Euler's number. Check $J,P,L>0$. For $0\le z\le cD$,
$$
 \psi(s+z)\le 1+Lz-Pz^2. \tag{2}
$$
Indeed $2\log(1+x)\le2x-x^2+2x^3/3$ for $x\ge0$. The weight log has second derivative at most $-2(K-V)$ on $[s,s+cD]$, including the concave extra factor. Thus $\log\psi(s+z)\le Lz-Jz^2$. Taylor's theorem for the exponential gives (2) using $|L-Jz|\le\max(L,JcD)$.

## Finite radial sign certificate

Apply [§§1–2 of the projection proof](../../weighted/README.md) with $0<s<1/2$, $N=n-1$, $c=(1-s)/N$, $0<D<4$, $T=24$, $h=T/N<1$. After logarithmic radial substitution the sign integral is that of $g\psi(t)$ against the gamma/beta measure in [§4](../../weighted/README.md). In its variables $x\ge0$, $|y|\le x$, $v\le D$,
$$
 t=\cosh(y/N)-(1-s)e^{(x-v)/N},\quad g=(t-s)/c.
$$
The checks $(1-s)e^{-D/N}>1/2$ and $\cosh h-(1-s)e^{(T-D)/N}<s$ discard $v\le0$ and $x\ge T$ as nonpositive. On the retained triangle put
$$
 C=\frac1{2N(1-h/3)},\quad Q=\frac{\cosh h}{2(1-s)N},
 \quad f_-=(x-v)_+,\quad f_+=(v-x)_+,\quad Z=f_-+C f_-^2 .
$$
Taylor expansion of the exponential and cosh gives
$$
 (1-D/(2N))f_+-Z\le g\le v-x+Qy^2-e^{-D/N}(x-v)^2/(2N).
$$
For $0\le t'\le h$ use $e^{t'}-1-t'\le (t')^2/[2(1-h/3)]$ by the power series. Check $QT<1$, $s-cT(1+CT)>0$, $s+cD<1$ so $0<t<1$ and $g\le D$. In particular
$$
 g^2\le(x-v)^2+E,\qquad E=2C f_-^3+C^2 f_-^4+2Qy^2 f_++Q^2y^4 .
$$
This follows by bounding the negative part by $Z$, and the positive part by $f_++Qy^2$.

Put $S=Lc-e^{-D/N}/(2N)>0$. Equations (1) and (2) now give
$$
 g\psi(t)\le v-x+Qy^2+S(x-v)^2+LcE
 +Hc^2Z^3+\tfrac23 W c^3 Z^4
 -P c^2(1-D/(2N))^3 f_+^3 .
$$
An arbitrary smaller positive value of $P$ works too. Replace $f_+^3$ in the negative term by its affine lower tangent at $v=D$,
$$
 (D-x)_+^3+3(v-D)(D-x)_+^2 .
$$
The resulting majorant is convex in $v$, so only the tests at 0 and $D$ are needed. Integrate on $[0,T]$ using the density $x^3e^{-x}/6$ and the conditional means $x^2/5,3x^4/35$ of $y^2,y^4$. The moments through order 8 follow the integer factorial formula in [§4](../../weighted/README.md). Both checks are strictly negative for every row. The original Cauchy–Schwarz argument therefore gives the occupied density bound
$$
 \Delta_n\le 2 M\exp[-Dn/(2N)]\left((1-s)/2\right)^{n/2}.
$$

## Replay and search

Run **python sprint/a03/verify.py** using python-flint. The [checker](verify.py) verifies the bracketing signs (all lower leading minors positive, full determinant negative then positive) and all conditions above by Arb interval arithmetic. The input field parity is $b$. Each upper decimal strictly exceeds the computed enclosure. The [replay log](replay.log) shows all 4,000 witnesses passed. Separately **python sprint/a03/compare.py** checks both exact endpoint ratios and compares historical tables when the starting git commit is available. See [comparison log](comparison.log).

The [search](search.py) uses SciPy for guesses only. It screens odd degrees $k_0-2,\ldots,k_0+1$ at $u=1-10/n$, then optimizes $u$ near 1 for the best trial degree. In 891 cases it selects $k_0-1$, in the others $k_0$. All reported witnesses have $b=0$. No optimization claim is needed for either parameter.

The [Taylor cross-check](audit.py) separately propagates the first five Taylor coefficients of the ordinary $C_j$ recurrence, bypassing the Jacobi differential and lowering identities. At the left bracket endpoint $R'>0$, so the largest root of $R'$ lies to its left by interlacing and the bracket proof for $R$. Every derivative is therefore monotone increasing throughout the bracket. Taking interval hulls of endpoint values gives a second enclosure for all three shape parameters $L,V,W$. The program checks overlap with the direct formulas for all rows, and also checks seven even examples at $u=1/2$, including their radial signs. See [audit log](audit.log).

### Separating the effects of the changes

The following exploratory decreases are percentages **relative to the preceding step**, rounded to two decimals. First change the sign certificate at the old endpoint degree $k_0$ with $u=0$, then change to the new row's $u$ at that same degree, and finally change the degree to the new row's $k$. The first column compares to the old CSV ratio_upper. The estimates use the floating objective in search.py, with $D$ recomputed at each step. The table illustrates the sources of the improvement. Only the final witnesses are needed for the proof.

| $n$ | Sharper radial test | Interior angle | Degree change |
|---:|---:|---:|---:|
| 97 | 10.11% | 8.27% | 0.77% |
| 128 | 6.79% | 8.39% | 0.61% |
| 256 | 3.09% | 8.49% | 0.23% |
| 512 | 1.70% | 8.55% | 0% |
| 1024 | 1.03% | 8.39% | 0% |
| 2048 | 0.67% | 8.31% | 0% |
| 4096 | 0.47% | 8.24% | 0% |
