# A five-point estimate for the packet norm

We improve the unit-circle threshold to $D\ge3.891$, assuming $q\ge .6366$ and a joint normalization of the real Gaussian operators. The [slit theorem](slit.md) then yields
$$
 \liminf_{n\to\infty}-\frac{\log_2\Delta_n}{n}\ge\tfrac12\log_2(2\pi/e)+2.315\cdot10^{-11}.
$$
The main step is to duplicate one corner of a rectangle by Cauchy–Schwarz. This increases the Gaussian parameter for the opposite corner, and a symmetry argument puts it far enough from the new Gaussian center. The other three or four variables can be summed using path operators with the exact determinant cost.

## Setup

Let $X_i$ be $N$ points in dimension $2m$ with minimum squared separation at least $.6366$ in the scaled norm $|v|^2=(\pi/m)\|v\|^2$. Throughout this proof $K_c(v)=e^{-mc|v|^2}$. Assume the real kernel matrices satisfy $\|K_c\|_{2\to2}\le1+c^{-m}$ for every $c>0$. By the [two-copy inequality](../lead/exponent/arc.md#the-two-copy-inequality), the same holds when the second set of points is translated by an arbitrary vector. All hypotheses pass to subsets.

Use the unit-circle packets of [the lead](../lead/exponent/arc.md#the-unit-circle) with $z=a+i b'$, $a,b'>0$, $a^2+(b')^2=1$, $D=b'/a$. For $D\ge 2+\sqrt5$ the lead argument applies, so take $3.891\le D\le4.237$. Write
$$
 t=1/D,\qquad \ell=1/(D+\sqrt{1+D^2}),\qquad
 h=\sqrt{1+D^2}/4,\qquad C=h-(t+\ell)/4=(D-t)/4,
 \quad \kappa=h+(t+\ell)/4.
$$
For each ordered quadruple put
$$
 P=X_i-X_j,\quad Q=X_k-X_l,\quad V=X_i-X_k,\quad W=X_j-X_l,\quad
 G=P-Q=V-W,\quad A=(P+Q)/2,\quad B=(V+W)/2.
$$
The absolute overlap sum for $\|H\|^2$ in the packet proof is $D^{-m}\sum_{ijkl}e^{-mE}$ with
$$
 E=t|A|^2+\ell|B|^2+h|G|^2
  =\tfrac t2(|P|^2+|Q|^2)+\tfrac\ell2(|V|^2+|W|^2)+C|G|^2 .
$$
We will prove
$$
 \sum_{ijkl}e^{-mE}\le 10 N (t\ell)^{-m} \tag{1}
$$
for all sufficiently large $m$, uniformly in the parameters and the set.

## Two tools

The first is the radial bound of [Astra 4](../a04/packets.md#radial-estimates), with different parameters. For $p$ arbitrary, the count of points with $|X_j-p|^2\le L$ is bounded above by $e^{m(B(L)+o(1))}$ for fixed $L>0$, where
$$
 c=\max(0,1-.3183/L),\qquad
 u=\tfrac12((1-c^2)^{-1/2}-1),\qquad
 B(L)=2[(1+u)\log(1+u)-u\log u].
$$
This is the hemisphere lift and spherical polynomial estimate in [Astra 22](../a22/README.md#correction-to-the-short-distance-count), with the above separation. With
$$
 r=C/\kappa,\qquad \beta=\kappa+C^2/\kappa
$$
we have uniformly
$$
 \sum_{|X_j-p|^2\le .67} K_C(X_j-p)\le2,\qquad
 \sum_{|X_j-p|^2\ge .337} K_\beta(X_j-p)
 \le (h^2/\beta)^m e^{-.0001m}. \tag{2}
$$
Indeed $C>.90849$, $\beta>1.8504$ and $\beta/h^2<1.83438$. In [duplicate.py](duplicate.py), 22 fixed intervals $[l,L]$ covering $[.15,.67]$ give $B(L)<.90849 l-.00005$ and 590 intervals covering $[.337,4]$ give $B(L)<1.8504 l-\log(1.83438)-.00022$. There is at most one point of squared radius at most $.15$. Beyond 4 use the shifted Gaussian estimate of [Astra 4](../a04/weighted.md#dyadic-decomposition-and-summation) at $.75$, giving
$$
 e^{-4m(1.8504-.75)}(1+(2/.75)^m)\le 2 e^{-m(\log(1.83438)+.00022)}.
$$
These fixed finite covers allow one common threshold for the $o(1)$ errors.

The second tool extends the Gaussian translation identity of [Astra 4](../a04/angle.md#an-exact-triangle-bound). Consider a translation-invariant real quadratic form $U$ on $k+1$ points, strictly positive off the diagonal, with scalar coefficients acting identically in all dimensions. Suppose for some ordering of the points the matrix $S$ of $U$ in the $k$ successive differences satisfies $S\preceq I$. Then
$$
 \sum_{i_0,\ldots,i_k} e^{-mU(X_{i_0},\ldots,X_{i_k})}
 \le 2^k N(\det S)^{-m}. \tag{3}
$$
To prove it use **ordinary unscaled** successive differences $z_j=X_{i_{j-1}}-X_{i_j}$, put $R=(I-S)^{1/2}$ and let $g$ consist of $k$ independent vectors of density $e^{-\pi\|v\|^2}$. The integrand equals
$$
 \mathbb E_g \prod_{j=1}^k
 \exp(-\pi\|z_j\|^2+2\pi\langle z_j,(R g)_j\rangle).
$$
For fixed $g$ these are successive kernel matrices of norms bounded by $2 e^{\pi\|(R g)_j\|^2}$, by completing the square and using the two-copy comparison at 1. Multiply the matrices between all-ones vectors, then integrate $e^{\pi\|R g\|^2}$ to obtain (3). The determinant equals any principal cofactor of the original form, since fixing one point at zero and passing to successive differences has determinant of modulus one.

## Easy regions of the sum

For the part $|G|^2\le .67$, replace the geometric mean of $K_t(P),K_t(Q)$ by their arithmetic mean, then interchange $i,k$ and $j,l$ to reduce to $K_t(P)$. For fixed $i,j$ the remaining truncated $K_C(G)$ in $k,l$ has row and column sums at most two by (2). Therefore this part is at most
$$
 2\sum_{ij}K_t(P)r_i r_j\le8 N(t\ell)^{-m},
 \qquad r_i^2=\sum_k K_\ell(X_i-X_k).
$$
Here we used the real operator bounds at $t,\ell$.

Without any truncation, the same argument using the two-copy comparison at $C$ gives the bound $8N(t\ell\min(C,1))^{-m}$. It holds for arbitrary positive $t,\ell\le1$, $C>0$ with $h=C+(t+\ell)/4$. On $|G|^2\ge10$ lower $h$ by $.2$ to extract $e^{-2m}$ and use $C-.2>.7$. On
$$
 J:=t^2 |A|^2+\ell^2 |B|^2\ge .51
$$
lower $t,\ell$ by $s t^2,s\ell^2$ respectively with $s=1.25$, keeping $h$ unchanged. Extract $e^{-.51s m}$. The new $C$ exceeds $.934$ and
$.51s+\log(.934(1-st)(1-s\ell))>0$
by the interval checks. Both tails therefore cost $o(N(t\ell)^{-m})$.

## Choosing a corner and duplicating its opposite

Restrict to $.67\le|G|^2\le10$ and $J\le.51$. View $E$ as a form on four vector variables, with matrix $Q_4$ and half-gradients $q_i,q_j,q_k,q_l$ in scaled coordinates. Explicitly
$$
 Q_4=\begin{pmatrix}
 \kappa&-T&-L&C\\
 -T&\kappa&C&-L\\
 -L&C&\kappa&-T\\
 C&-L&-T&\kappa
 \end{pmatrix},\qquad T=C+t/2,\quad L=C+\ell/2,
$$
$$
 q_i=hG+(tA+\ell B)/2,\qquad q_l=hG-(tA+\ell B)/2 .
$$
Here each $q$ is a row of $Q_4$ applied to the four positions. In this section the letters for corners denote slots even when two point indices coincide. The form $M=E-|q_l|^2/\kappa$ is independent of the last point by completing the square. Its half-gradient at $i$ is $m_i=q_i-r q_l$.

Use the four symmetries generated by interchanging rows or columns of the array $\bigl(\begin{smallmatrix} i&j\\ k&l\end{smallmatrix}\bigr)$. The average of $2|q_i|^2-|m_i|^2$ over them is
$$
 (2-(1-r)^2)h^2|G|^2+(2-(1+r)^2)J/4 > .3377\,\beta^2.
$$
Indeed the signs on the three modes $G,A,B$ are distinct nontrivial characters of the two flips, so cross terms average to zero. The inequality follows from the parameter checks at $|G|^2=.67$, $J=.51$ as the second coefficient is negative. Consequently the remaining sum is bounded by four times its restriction to
$$
 2|q_i|^2-|m_i|^2\ge.3377\,\beta^2. \tag{4}
$$
Call this restricted set of ordered quadruples $\mathcal R$, retaining the preceding bounds on $|G|^2,J$.

For fixed $i,j,k$ put $L_{ijk}=\sum_{l:\,(i,j,k,l)\in\mathcal R}e^{-m|q_l|^2/\kappa}$. By Cauchy–Schwarz
$$
 \left(\sum_{\mathcal R} e^{-mE}\right)^2\le
 \left(\sum_{ijk}e^{-mM}\right)\left(\sum_{ijk}e^{-mM}L_{ijk}^2\right). \tag{5}
$$
For each nonempty conditional sum, draw $l,l'$ independently with probabilities proportional to the terms in $L_{ijk}$. Put $q'_i,q'_{l'}$ for the rows evaluated on the second quadruple. The five-point form and its half-gradient at $i$ are
$$
 E_5=M+(|q_l|^2+|q'_{l'}|^2)/\kappa,
 \qquad b_i=q_i+q'_i-m_i.
$$
Since $m_i$ is fixed, independence gives
$$
 \mathbb E |b_i|^2=2\mathbb E |q_i|^2-|m_i|^2+2|\mathbb E q_i-m_i|^2
 \ge.3377\,\beta^2 .
$$
But $|q_i|,|q_l|\le h\sqrt{10}+\sqrt{1.02}/2<5$ by the bounds on $G,J$, hence $|b_i|\le20$. As $\beta>1.8$, the probability of $|b_i|^2/\beta^2\ge .337$ is at least $10^{-6}$ by this first moment bound. Therefore
$$
 \sum_{ijk} e^{-mM} L_{ijk}^2
 \le10^6 \sum_{i,j,k,l,l':\, |b_i|^2/\beta^2\ge.337} e^{-mE_5}. \tag{6}
$$
On the right all other restrictions were discarded.

## Eliminating the opposite corner

The diagonal entry for $i$ in $E_5$ is $\kappa+C^2/\kappa=\beta$, so
$$
 E_5=N_4+|b_i|^2/\beta,
 \qquad b_i/\beta=X_i-p(j,k,l,l'),
$$
where $N_4$ does not involve $i$. For fixed $j,k,l,l'$ sum first over $i$ using (2). The remaining form $N_4$ and the three-point form $M$ in (5) satisfy (3), for the orders $(j,l,l',k)$ and $(j,i,k)$ respectively. This is a finite matrix inequality detailed below.

The cofactor of $Q_4$ is $t\ell h$ by the determinant-one change from three independent differences to $A,B,G$. Eliminating $l$ divides this cofactor by $\kappa$, adding back two independent copies multiplies it by $\kappa^2$, and eliminating $i$ divides it by $\beta$. Each assertion follows by taking a cofactor at $j$ and completing the square. All these forms are positive definite modulo translations, since the original $E$ is, and the added squares have positive coefficients in each new variable. Thus (3) gives
$$
 \sum_{ijk}e^{-mM}\le 4N(t\ell h/\kappa)^{-m},\qquad
 \sum_{jkll'}e^{-mN_4}\le 8N(t\ell h\kappa/\beta)^{-m}.
$$
Combining with (5), (6), and the row cost $(h^2/\beta)^m e^{-.0001m}$ in (2), we obtain
$$
 \sum_{\mathcal R} e^{-mE}\le 10^3\sqrt{32}\,N(t\ell)^{-m}e^{-.00005 m}.
$$
This proves (1).

## Interval verification and transfer

The [replay](duplicate.py) uses 128-bit Arb intervals. It builds $M$ by Schur complementation in $Q_4$, writing the eliminated row and column as zeros. It builds $E_5$ by adding to $Q_4$ (padded with zeros) the outer product of $(C,-L,-T,0,\kappa)$ divided by $\kappa$, then eliminates $i$ to obtain $N_4$. For an ordering $i_0,\ldots,i_k$ and matrix $Q$ the matrix of the form in successive differences is
$$
 S_{ab}=\sum_{r=0}^a\sum_{s=0}^b Q_{i_r i_s}\quad(0\le a,b<k),
$$
by setting the last point to zero and summing the differences. The code checks positive successive pivots of $I-S$ by interval Schur complements. It bisects $[3.891,4.237]$ into 284 certified intervals for these checks and the scalar estimates. The two shell checks bisect until the displayed inequalities hold at interval endpoints, using monotonicity of $B$.

For unweighted packets (1) gives $\|H\|^2\le10N\ell^{-m}$ by restoring $D^{-m}$. For the dyadic packet proof in [Astra 4](../a04/weighted.md), the indices of $H$ run over a class $I$ with $u_i\in(h_0,2h_0]$. Bound each product of four weights in the absolute sum by $16h_0^4$ and use $|I| h_0^4\le \|u_I\|_4^4$, so $\|H\|^2\le160\ell^{-m}\|u_I\|_4^4$. This changes only the fixed constant in the two-class estimate. The far classes are unchanged. Consequently $|z-i|^m|1+f(z)|\le O(m)$ uniformly on this arc for the normalized families in [the slit argument](slit.md#finite-operators-and-unrestricted-packings).

Set $Y_0=3.9541$. The ratio in that proof is $x-1/(4x)$ with $x=(Y+e^{-\pi Y}/2)/(1-2Ye^{-\pi Y})$. This is increasing on $Y\ge Y_0$, since the numerator of $x'$ is $1-(\pi/2+2\pi Y^2)e^{-\pi Y}+e^{-2\pi Y}>0$. At $Y_0$ it exceeds $3.891$ by the replay. The slit theorem with this $Y_0$ gives the stated gain.

## Explicit finite result

With the [effective contour estimates](../a15/slit.md), for **every** $n\ge2.16\cdot10^{28}$,
$$
 -\frac{\log_2\Delta_n}{n}\ge\tfrac12\log_2(2\pi/e)+2.3374\cdot10^{-11}.
$$
Indeed the packet proof here holds as stated for $m\ge10^{24}$ by the [finite spherical-code error](../a15/radial.md). On the two radial covers the $o(1)$ in the shell exponent is at most $10^{-7}$, so (2) follows using the factors 22 and 590. The two easy tails in units of $N(t\ell)^{-m}$ are bounded by $8e^{-m(2+\log .7)}$ and $8 e^{-.001m}$ by the interval checks. Adding these and $4\cdot10^3\sqrt{32}e^{-.00005m}$ to the short-region factor 8 gives less than 10. Our dyadic packet estimate with squared $H$ coefficient 160 is within the 256 allowance in [the finite proof](../a15/slit.md#normalization-and-packets), and the elementary two-copy argument suffices for $D\ge 4.237$. Thus the $m^2$ packet assumption there holds at $Y_0=3.9541$.

The [replay](duplicate.py) gives $b=\pi\cdot.318/(2\cosh^2(\pi Y_0))$ and $m b^{5/2}\ge\log m$ at $m=1.08\cdot10^{28}$, hence also for larger $m$ by monotonicity of $m/\log m$. The effective proof therefore applies with gap $p(1-(1-100\sqrt b)b)$, giving the stated gain since $(1-100\sqrt b)b/(2\log 2)>2.3374\cdot10^{-11}$.
