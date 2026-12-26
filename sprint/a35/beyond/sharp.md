# A sharp matrix entropy inequality

For a compactly supported bounded Hermitian positive semidefinite
matrix function $A$ on $\mathbb R^n$ with square integrable weak
gradient, normalize
$$
 \int\operatorname{tr} A^2=1,\quad
 E=\int\sum_{j=1}^n\|\partial_j A\|_{\rm HS}^2,\quad
 R=A^2,\quad \rho=\int R,\quad
 D=\int\operatorname{tr}(R\log R)-\operatorname{tr}(\rho\log\rho).
$$
All logs are natural and we set $0\log0=0$ on eigenvalues. We prove
$$
 \boxed{\quad E e^{-2D/n}\ge4n,\qquad
          E\left\|\int A\right\|_{\rm HS}^{4/n}\ge4n.\quad} \tag{1}
$$
The first constant is sharp already for $n=1$ allowing arbitrary
finite matrix size by [the Gaussian construction](gaussian.md).
Products give sharpness in other dimensions. This shows the
[one-dimensional criterion](entropy.md) has exact infimum 4.
The second inequality gives a universal [barrier for the
representation graph method](universal.md) with no bound on
the number of rows or types. The proof uses a family of convex
quadratic expressions in derivatives and integrates their logarithms.

## 1. Heat evolution and quadratic forms

Restrict the matrices to the range of $\rho$, which contains the
range of $A$ almost everywhere. For positive matrices $X$ and
Hermitian $Y$ put, for $0<s<1$,
$$
 M_s(X,Y)=
 \sum_{i,j}\frac{|Y_{ij}|^2}{s x_i+(1-s)x_j}
$$
in a basis diagonalizing $X$, with $x_i$ its eigenvalues.
Take $0/0=0$ and positive over zero infinite.
This is jointly convex, since it is the supremum over complex matrices
$C$ of
$$
 2\operatorname{Re}\operatorname{tr}(C^*Y)
 -s\operatorname{tr}(C^*X C)-(1-s)\operatorname{tr}(C^* C X).
$$
Indeed optimize each entry separately in that basis.
Write $I_s(R)=\int\sum_j M_s(R,\partial_j R)$.
With $G_t$ the centered Gaussian of covariance $t I_n$ put
$R_t=G_t*R$. The following inequality uses only scalar convolution,
$$
 I_s(R_t)\le\frac{I_s(R)}{1+t I_s(R)/n}. \tag{2}
$$
For each derivative inside the convolution use a fraction $a$ on
$R$ and $1-a$ on the Gaussian. At the output point $y$ apply convexity
with mixing density $G_t(y-x)\,dx$ and inputs
$$
 X=R(x),\qquad
 Y=a\,\partial_j R(x)+(1-a)\,\partial_j\log G_t(y-x)\,R(x).
$$
Integrating in $y$, the cross term vanishes by the zero mean Gaussian
score. The last square gives $\operatorname{tr}R(x)/t$ before
multiplication by $(1-a)^2$, using $M_s(X,X)=\operatorname{tr}X$.
Summing gives $a^2 I_s(R)+(1-a)^2 n/t$. Minimizing proves (2).
The finiteness of $I_s(R)$ on the open interval also follows below.

Write $D_t$ for the conditional expression $D$ with $R_t$ in place
of $R$. For $t>0$, $R_t$ is positive definite. The heat equation
and integration by parts give
$$
 -2D'_t
 =\int \sum_j\operatorname{tr}((\partial_j R_t)
                               \partial_j\log R_t)
 =\int_0^1 I_s(R_t)\,ds. \tag{3}
$$
The second equality follows since the divided difference of $\log$
at positive $x,y$ is $\int_0^1 (sx+(1-s)y)^{-1}ds$.
For a direct derivation of the matrix derivative, differentiate the
integral of $(1+u)^{-1}I-(X+uI)^{-1}$ over $u>0$.
To justify these calculations, take a compact positive time interval.
If the original support lies in a radius $C$ ball, $R_t(y)$ lies between
$G_t(y)e^{-C|y|/t-C^2/(2t)}\rho$ and $G_t(y)e^{C|y|/t}\rho$.
The derivatives have Gaussian upper bounds with polynomial factors
and the same linear exponential correction. This controls the log,
the differentiated log and the boundary terms.

We have $D_t\to D$ as $t\downarrow0$, by convergence of the bounded
densities at Lebesgue points and a uniform integrable Gaussian bound
on their entropy tails. At large time,
$$
 D_t\le-\tfrac n2\log(2\pi e t)+o(1).
$$
Indeed apply operator monotonicity of $\log$ to the upper matrix
bound just given, using the same inverse integral. The term in
$\log\rho$ cancels. Under the scalar density $\operatorname{tr}R_t$
the second moment is $nt+O(1)$ and the first absolute moment is
$O(\sqrt t)$. This proves the claimed estimate.
Integrating (2) and (3), first from a positive time to $T$ and
then sending the lower endpoint to zero, gives
$$
 D\le -\frac n2\log(2\pi e)+
      \frac n2\int_0^1 \log\left(T^{-1}+I_s(R)/n\right)ds+o(1)
      \qquad(T\to\infty). \tag{4}
$$
The log integral is finite by the explicit estimates below.

## 2. Integrating the logarithms sharply

At a point choose a basis diagonalizing $A$ with eigenvalues
$a_i\ge0$. If $B=\partial_j A$, then
$(\partial_j R)_{kl}=(a_k+a_l)B_{kl}$. Pair the two ordered entries
$kl,lk$ using Hermiticity. For $a=a_k$, $b=a_l$, $a^2+b^2>0$, put
$$
 u=\frac{2ab}{a^2+b^2}\in[0,1],\qquad x=|2s-1|.
$$
The average of their two multipliers on $|B_{kl}|^2$ is
$$
 \frac{(a+b)^2}2\left(
  \frac1{s a^2+(1-s)b^2}+\frac1{s b^2+(1-s)a^2}\right)
 =\frac{2(1+u)}{1-(1-u^2)x^2}.
$$
This includes diagonal entries. The multiplier is zero if both
eigenvalues vanish. In particular $I_s\ll E/(s(1-s))$.
Now the elementary integral
$$
 \int_0^1\frac{\sqrt{1-x^2}}{1-(1-u^2)x^2}\,dx
   =\frac{\pi}{2(1+u)}
$$
follows by $x=\sin\theta$ and a tangent substitution.
This cancels the dependence on the pair of eigenvalues and yields
$$
 \int_0^1 w(s) I_s(R)\,ds\le E,\qquad
 w(s)=\frac{\sqrt{1-(2s-1)^2}}{\pi}.
$$
Consequently Jensen on the uniform interval yields
$$
 \int_0^1\log(T^{-1}+I_s/n)\,ds
 \le \log\left(T^{-1}\int_0^1 w+E/n\right)
             -\int_0^1\log w .
$$
Here $-\int\log w=\log(\pi e/2)$.
Using this in (4) and letting $T$ tend to infinity gives
$D\le(n/2)\log(E/(4n))$, the first inequality of (1).

## 3. From entropy to the matrix Nash bound

Take eigenbases of $A(x)$ and $\rho$ with eigenvalues $a_i(x),r_j$
and squared overlaps $c_{ij}(x)$. Under the probability law with
density $a_i(x)^2 c_{ij}(x)\,dx$, the expectation of
$\log(a_i(x)^2/r_j)$ is $D$ by summing both marginals. Thus
$$
 e^{-D/2}\le\int\operatorname{tr}(A(x)\sqrt\rho)\,dx
            \le\left\|\int A(x)\,dx\right\|_{\rm HS},
$$
using Jensen and $\operatorname{tr}\rho=1$. The argument uses
only spectral projectors, since each repeated eigenvalue may be
grouped before integration. This proves the second claim of (1).
The same bound holds for every nonzero trial after normalization.
