# Gaussian averaging before duplicating a corner

The [five-point packet estimate](../a14/duplicate.md) holds with its same constant 10 for all $m=n/2\ge10^{24}$ under either pair of hypotheses

| minimum scaled squared separation $q$ | minimum packet ratio $D$ | slit height $Y_0$ |
|---|---|---|
| $.6366$ | $3.8884$ | $3.95154$ |
| $.6366197$ | $3.88832$ | $3.95146$ |

The assumption on the real Gaussian operators is unchanged. With the second line, the [localized contour theorem](../lead/exponent/finite.md#variable-slit-and-alternative-envelope) yields
$$
 -\frac{\log_2\Delta_n}n\ \ge\ \frac12\log_2(2\pi/e)+
 \begin{cases}
 2.332\cdot10^{-11} & n\ge2\cdot10^{24},\\
 2.3768\cdot10^{-11} & n\ge10^{27}.
 \end{cases}
$$
Both estimates hold in their indicated ranges. The [interval checks](check.py) include the substitution in the localized theorem with $c=.318$. The strict lower bound $2(1-b)/\pi>.6366197$ ensures the required separation whenever the normalized gap is at least the contour threshold $q_0$.

## How to change the Gaussian parameter

Use the notation of [the original proof](../a14/duplicate.md). Work with $D\le4.237$ as the two-copy estimate takes care of the rest. Set
$$
 \beta=1.7152,\qquad d=\frac12\left(1+\frac{\beta-\kappa}{Cr}\right),\qquad
 a=\kappa\frac{1-d}{2d-1},\qquad u=\frac{\kappa a}{\kappa+a}.
$$
Here $1/2<d<1$, $a>0$, $d=(\kappa+a)/(\kappa+2a)$. The letter $a$ in this note denotes the averaging parameter. The choice of $\beta$ nearly minimizes the cost of the spherical bound relative to $\beta^{-m}$. We can choose it freely in a neighborhood by inserting one continuous Gaussian variable in Cauchy–Schwarz.

For fixed $i,j,k$, let $w_l=q_l/\kappa$ and let $L$ be the sum of $K_\kappa(w_l)$ over the allowed $l$ (the restriction is given below). Integrate in ordinary unscaled coordinates, with the original scaled norm still used in $K_c$. Then
$$
 L=\int \sum_l K_\kappa(w_l)a^mK_a(y-w_l)\,dy.
$$
Apply Cauchy–Schwarz with probability density $u^m K_u(y)$. On expanding the square the second factor has positive pair weights, with integrand
$$
 \left(\frac{a^2}u\right)^m
 K_\kappa(w_l)K_\kappa(w_{l'})\,
 \frac{K_a(y-w_l)K_a(y-w_{l'})}{K_u(y)}.
$$
Completing the square in $y$, whose coefficient is $2a-u>0$, yields
$$
 L^2\le c_*^m\sum_{l,l'} e^{-mV},\qquad
 V=2d\kappa\left|\frac{w_l+w_{l'}}2\right|^2+
 \frac{\kappa+a}2 |w_l-w_{l'}|^2,\qquad
 c_*=\frac{a^2}{u(2a-u)}=\frac{d(\kappa+a)}{\kappa}.
 \tag{1}
$$
Indeed the mean coefficient is $2(\kappa+a)-4a^2/(2a-u)=2d\kappa$. Crucially, after normalizing the pair weights on the right, $l,l'$ are independent with the same distribution **conditional on $y$** in this integral representation. The restriction on $l$ or $l'$ uses only its own quadruple and is the same in both sums.

## Selecting a corner

Use the original easy regions with $.668$ replacing $.67$, and $.933$ in place of $.934$ for the lowered $J$ parameters. The bounds on the long region are $.668\le|G|^2\le10$ and $J\le.51$. Write $v=rq_l$ and $m_i=q_i-v$ as in the original proof. Restrict the sum to those quadruples satisfying
$$
 |m_i|^2+4d\langle m_i,v\rangle+2d^2|v|^2\ge.3405\,\beta^2.
 \tag{2}
$$
The inner product here is scaled like the squared norm. Defining $A_d(x)=(1-x)^2+4dx(1-x)+2d^2x^2$, the average of the left side over the four flips is
$$
 A_d(r)h^2|G|^2+A_d(-r)J/4\ge .668 A_d(r)h^2+.51 A_d(-r)/4>.3405\,\beta^2.
$$
Indeed $q_l=hG-(tA+\ell B)/2$ and $m_i=(1-r)hG+(1+r)(tA+\ell B)/2$. The flips cancel the mixed terms, and $A_d(-r)<0<A_d(r)$. Thus it costs at most a factor four to impose (2).

The five-point form is now $M+V$, where $M=E-\kappa|w_l|^2$ is unchanged. Its half-gradient at $i$ and its diagonal coefficient there are
$$
 b_i=m_i+d(v+v'),\qquad \kappa-Cr+2dCr=\beta .
$$
For each nonempty conditional sum, fix $y$ in the representation of (1). By independence,
$$
 \mathbb E|b_i|^2=\mathbb E\left[|m_i|^2+4d\langle m_i,v\rangle+2d^2|v|^2\right]+2d^2|\mathbb E v|^2
 \ge .3405\,\beta^2.
$$
We still have $|b_i|\le20$ since $|q_i|,|q_l|,|q'_{l'}|<5$ and $d,r<1$. Therefore $|b_i|^2/\beta^2\ge.34$ has conditional probability at least $10^{-6}$ by $.0005\beta^2>10^{-6}\cdot20^2$. Integrating gives the same fraction of the full sum on the right of (1), since $b_i$ does not involve $y$. Drop all other restrictions after paying $10^6$.

## Determinant cancellation

For the restricted sum $T$ of $e^{-mE}$, Cauchy–Schwarz first over triples as in the original proof, then (1) and the probability bound, give
$$
 T^2\le10^6 c_*^m\left(\sum_{ijk}e^{-mM}\right)
 \sum_{ijkll':\, |b_i|^2/\beta^2\ge.34} e^{-m(M+V)}.
$$
The form $N_4=M+V-|b_i|^2/\beta$ is independent of $i$. With $j,k,l,l'$ fixed, $b_i/\beta$ is a translate of $X_i$. Use the radial bound below and apply the path lemma to both $N_4$ and $M$. The orders are $(j,l,l',k)$ and $(j,i,k)$ respectively. In the first path set $X_k=0$, $X_j=U+V_0+W$, $X_l=V_0+W$, $X_{l'}=W$ and $Z=W+V_0/2-(1-t/(2\kappa))X_j$. Then
$$
 N_4=\left(t-\frac{t^2}{4\kappa}\right)|X_j|^2+2d\kappa|Z|^2+
 \frac{\kappa+a}{2}|V_0|^2-
 \frac{1}{\beta}\left|\left(-t+\frac{t(t+\ell)}{4\kappa}\right)X_j+2dCZ\right|^2 .
$$
This follows by setting $X_i=0$ in the expression defining $N_4$, using the [direct formula for $M$](README.md#analytic-checks). The interval check verifies positive leading determinants of $I-S$ for this form. Positivity of $S$ follows by completing the square in the positive form on differences. For $M$, $S\preceq\operatorname{diag}(t,\ell)$ directly.

The two cofactors are $t\ell h/\kappa$ for $M$ and $t\ell h\kappa c_*/\beta$ for $N_4$. In fact the transformation $(w_l,w_{l'})\mapsto ((w_l+w_{l'})/2,w_l-w_{l'})$ has determinant of modulus one. Its quadratic coefficients multiply to $d\kappa(\kappa+a)=\kappa^2 c_*$. This multiplies the cofactor for $M$, and eliminating $i$ divides by $\beta$. Thus the full factor $c_*^m$ from (1) cancels.

## Numerical margins

For either line of the table, with $D_0$ its lower endpoint, the uniform radial bounds are
$$
 \sum_{|X_i-p|^2\le.668}K_C(X_i-p)\le2,\qquad
 \sum_{|X_i-p|^2\ge.34}K_\beta(X_i-p)\le(h^2/\beta)^m e^{-10^{-6}m}.
$$
In the short estimate $C>.9077$, there is at most one point of squared radius at most $.15$, and 18 intervals cover $[.15,.668]$ with $B(L)<.9077l-.0001$ at the interval endpoints $[l,L]$. In the long estimate at most 7418 intervals cover $[.34,4]$ with
$$
 B(L)<\beta l-\log\left(\frac{16\beta}{1+D_0^2}+10^{-7}\right)-1.5\cdot10^{-6}.
$$
Here $B$ uses $c=\max(0,1-q/(2L))$ with the table's separation lower bound. The [finite spherical bound](../a15/radial.md) costs $10^{-7}$ in both exponents. Beyond 4 use the original shifted bound at $.75$, which fits the latter exponent with a factor two. Combining with the determinant computation yields
$$
 T\le10^3\sqrt{32}\,N(t\ell)^{-m}e^{-5\cdot10^{-7}m}.
$$
The factor four for the flips, and the original $|G|^2$ and $J$ tails, fit within one additional unit of $N(t\ell)^{-m}$ for $m\ge10^{24}$. This proves the claimed packet estimate. The [finite dyadic transfer](README.md#finite-transfer-and-replay) is unchanged. [The replay](check.py) also checks the ratio on the midline, the gap requirement and both numerical gains.
