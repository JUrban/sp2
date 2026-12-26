# A finite graph barrier without separation or bounded labels

Here $\log$ is natural, $\Lambda=\tfrac12\log(2\pi/e)$ and $p$ counts
**ambient** rows, with $p-1$ stabilizer rows. We give a dimension-uniform
lower bound on the numerical objective of the single-type graph method.
The proof uses the elementary rational transition formula (76) and
the dimension product. It requires no limiting edge law or minimum gap.
The conclusion concerns a method for upper bounds. It gives no lower
bound on the density of packings.

Take any $p\ge1$, $n\ge2p+2$, $m=n-2p-1$. Use the interlacing weights
and full graph of [the finite formulas](../longer.md). For any finite,
nonnegative, nonzero vector $v$, put
$$
 q=\frac{\langle v,Jv\rangle}{\|v\|^2},\qquad
 P=\frac{(\sum_\lambda v_\lambda\sqrt{D_\lambda/d})^2}{\|v\|^2}.
$$
Then $q<1$ and
$$
 \boxed{\quad P\left(\frac{1-q}2\right)^{m/2}
 \ \ge\ \frac{m^m e^{-m}}{m!\binom{n/2-1}{p-1}}\,e^{-m\Lambda} .\quad} \tag{1}
$$
In particular for $p=o(n)$ and
$p\log(1/(1-q))=o(n)$ this rules out a strict exponential improvement
over $\Lambda$ by the raw graph objective with exponent $n/2$.
The binomial need not have an integral upper parameter.
Indeed its log is $O(p\log(en/p))$ by the elementary factorial bound.
These hypotheses include every $p=o(n)$ for fixed angles bounded away
from 1, without bounding the ambient or stabilizer weights.

## Ground-state estimate

Write $b=m/2$, $\rho=b+1/2$, and use the shifted coordinates
$$
 h_i=\lambda_i+n/2-i,\qquad
 g_i=\mu_i+(n-1)/2-i.
$$
Here $h_p\ge\rho$, $h_i\ge g_i+1/2$, $g_i\ge h_{i+1}+1/2$.
Let $T_\lambda(u)$ be the transition probability for increment $+1$
at $u=h_i$ or $-1$ at $u=-h_i$. Equivalently take the residues of
$$
 M_\lambda(z)=
 \frac{(z+\rho)\prod_j((z+1/2)^2-g_j^2)}{\prod_i(z^2-h_i^2)}
 =\sum_{u}\frac{T_\lambda(u)}{z-u}.
$$
These are nonnegative, vanish at forbidden moves and sum to 1.
For the reverse move the label is $-u-1$.
Use
$$
 \theta(u)=\sqrt{\frac{u+1-\rho}{u+\rho}}
 =1-\frac1\pi\int_{-b}^b
     \sqrt{\frac{b-t}{b+t}}\,\frac{dt}{u+1/2-t}.
$$
This identity follows by $t=b\cos y$ and the elementary integral
of $1/(z-b\cos y)$ on $0<y<\pi$ for $|z|>b$.
Omit forbidden moves before evaluation. For all remaining moves
$\theta>0$ and $\theta(u)\theta(-u-1)=1$.
Apply the arithmetic-geometric mean inequality on each edge with
two quantities $v_\lambda^2 T_\lambda(u)\theta(u)$ and its reverse.
Using $J_e$ equal to the geometric mean of the opposite probabilities gives
$$
 1-q\ \ge\ \sum_\lambda \frac{v_\lambda^2}{\|v\|^2} Z_\lambda,\qquad
 Z_\lambda=1-\sum_u T_\lambda(u)\theta(u).
$$
The Cauchy transform evaluates this deficiency exactly,
$$
 Z_\lambda=\frac1\pi\int_{-b}^b
 \sqrt{b^2-t^2}\,
 \frac{\prod_j(g_j^2-t^2)}{\prod_i(h_i^2-(t-1/2)^2)}\,dt>0 . \tag{2}
$$
The possible singular endpoint when $h_p=\rho$ is integrable.
By Jensen, writing $I(x)=\int_{-b}^b \log(x-t)\,dt$ for $x\ge b$,
$$
 \frac m2\log Z_\lambda
 \ge \frac m2\log(m/\pi)+\frac{I(b)}2+\sum_j I(g_j)-\sum_i I(h_i).
 \tag{3}
$$
Here we used $I(h-1/2)+I(h+1/2)\le2I(h)$ by concavity, and
$I(b)=m\log m-m$.

## Dimension estimate

Define $V(y)=\prod_{i<j}(y_i-y_j)$ for decreasing coordinates,
$h^2=(h_i^2)_i$ and similarly for $g^2$, and set
$$
 Q_l(x)=\prod_{j=1}^{l}(x+(l+1)/2-j),\qquad
 N(l,p)=2^{-p}\prod_{j=0}^{p-1}(l+2j+1)! .
$$
The Weyl products in either parity give
$$
 \frac{D_\lambda}{d}
 =\frac{N(m+1,p-1)}{N(m,p)}
 \frac{V(h^2)}{V(g^2)}
 \frac{\prod_i h_i Q_m(h_i)}{\prod_j g_j Q_{m+1}(g_j)} . \tag{4}
$$
For example the zero tail in even ambient dimension has shifted values
$0,1,\ldots,(m-1)/2$ giving $h Q_m(h)$ from the squared differences.
In odd dimension the positive half-integer tail provides $Q_m(h)$
and the additional Weyl factor gives $h$. At the trivial weight,
$h=\rho+j$ for $0\le j<p$. Its factor $Q_m(h)=(m+j)!/j!$
times all pair factors with lower shifts is $(m+2j)!$.
Multiplication by $h$ and over $j$ gives $N$. The stabilizer has
parameters $(m+1,p-1)$.

We use the exact spacing estimate
$$
 \frac{V(h^2)}{V(g^2)}\ge(p-1)!\prod_{j=1}^{p-1}2g_j . \tag{5}
$$
Indeed the integral of $V(y)$ over independent intervals
$h_{i+1}^2\le y_i\le h_i^2$ equals $V(h^2)/(p-1)!$.
Integrate the determinant of descending powers row by row to see this.
The result is a determinant of consecutive differences of positive
powers, divided by $(p-1)!$. It equals the stated Vandermonde by
row subtraction and expansion along the column of ones.
Restrict to the subintervals $(g_i-1/2)^2\le y_i\le(g_i+1/2)^2$.
Now the integral of $y_i^k$ is $2g_i$ times a monic polynomial
in $g_i^2$ of degree $k$, by the binomial theorem.
The restricted integral is therefore $V(g^2)\prod_i 2g_i$, proving (5).

The midpoint and trapezoid rules for the concave log give
$$
 \log Q_m(h)\ge I(h),\qquad
 \log Q_{m+1}(g)\le I(g)+\tfrac12\log(g^2-b^2).
$$
Use $h_i\ge g_i$ for $i<p$ and $h_p\ge\rho$. Combining with (4) and (5),
$$
 \log(D_\lambda/d)\ge
 \sum_i I(h_i)-\sum_j I(g_j)-\log m!-\log\binom{n/2-1}{p-1}.
$$
In fact the constant before taking logs is
$2^ {p-1}(p-1)!\rho N(m+1,p-1)/N(m,p)$.
Adding (3) and subtracting $(m/2)\log 2$ gives (1) at a single site
with $Z_\lambda$ in place of $1-q$.
Finally $P\ge\sum_\lambda v_\lambda^2(D_\lambda/d)/\|v\|^2$.
Taking the same squared-entry average of both log inequalities,
and applying Jensen to both, proves (1).
