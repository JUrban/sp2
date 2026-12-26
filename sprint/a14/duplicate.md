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
