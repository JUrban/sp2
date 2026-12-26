# A one-dimensional entropy criterion for unrestricted packings

Use any bounded, compactly supported real symmetric positive
semidefinite matrix function $A(x)$ on the real line with
square integrable weak derivative. Normalize
$\int\operatorname{tr} A(x)^2\,dx=1$, and put
$$
 \rho=\int A(x)^2\,dx,\qquad
 D=\int \operatorname{tr}(A(x)^2\log A(x)^2)\,dx
                -\operatorname{tr}(\rho\log\rho),\qquad
 E=\int\|A'(x)\|_{\rm HS}^2\,dx .
$$
Use natural logarithms and $0\log0=0$ on eigenvalues. Then
$$
 \boxed{\quad\limsup_{n\to\infty}\Delta_n^{2/n}
       \le \frac{e}{8\pi} E e^{-2D} .\quad} \tag{1}
$$
In particular **any one** such finite matrix curve with
$E e^{-2D}<4$ would give an improvement over the benchmark
$e/(2\pi)$ using [finite heat graphs](heat.md).
The [Gaussian calculation](gaussian.md) approaches 4.
A universal lower bound of 4 follows independently from
[the sharp entropy inequality](sharp.md).

## Two spectral truncations

Write $a=\int\operatorname{tr} A^2\log A^2$ and
$b=\operatorname{tr}\rho\log\rho$, so $D=a-b$.
In dimension $n$ consider
$$
 C(x)=A(x_1)\otimes\cdots\otimes A(x_n).
$$
Use the $L^2$ Hilbert–Schmidt norm throughout. This field has norm
one, $\int C^2=\rho^{\otimes n}$, and it is equivariant for coordinate
permutations acting by permuting the tensor factors.
Fix any $\epsilon>0$. At each $x$ keep the part $C_1$ of $C$
on eigenvalues whose square is at least $e^{n(a-\epsilon)}$.
Also let $P$ be the projection onto eigenvalues of $\rho^{\otimes n}$
at most $e^{n(b+\epsilon)}$. Put $B=P C_1 P$. Both operations
preserve positive semidefiniteness and equivariance.

For some $c>0$ depending only on the trial and $\epsilon$,
$$
 \|B-C\|_2=O(e^{-cn}),\qquad
 \left\|\int B\right\|_{\rm HS}^2\le e^{-n(D-2\epsilon)}. \tag{2}
$$
For the first claim take the probability distribution on $x,j$
with density equal to the $j$th eigenvalue of $A(x)^2$.
The log eigenvalue has mean $a$ and finite exponential moments in
a neighborhood of zero by boundedness and compact support.
The discarded squared norm in $C_1$ is the probability that a sum
of $n$ independent copies lies below $n(a-\epsilon)$.
Exponential Markov with a sufficiently small negative parameter
bounds it by $e^{-c' n}$, since the derivative of the centered log
moment generating function vanishes at zero. Similarly
$\|(I-P)C\|_2^2=\operatorname{tr}((I-P)\rho^{\otimes n})$
is exponentially small by using the eigenvalues of $\rho$ as
probabilities and their logs as observations. The same holds for
$C(I-P)$. The triangle inequality and contraction of compression
prove the first estimate.

For the other estimate $C_1\preceq e^{-n(a-\epsilon)/2}C^2$
pointwise. Thus
$\int B\preceq e^{-n(a-\epsilon)/2}P\rho^{\otimes n}P$.
Squaring in the trace and using $\operatorname{tr}\rho^{\otimes n}=1$
gives (2). Here trace of the square is monotone on the positive
cone, as follows by taking the trace of the product of the
difference and the sum.

## Heat and irreducible blocks

For the one-dimensional Gaussian convolution in [the heat proof](heat.md)
put $\varphi(t)=\int\operatorname{tr}A H_t A$.
Then $0<\varphi(t)<1$ and
$\varphi(t)=1-tE+o(t)$ as $t\downarrow0$, by Plancherel and the
multiplier $e^{-t\xi^2}$ in angular frequencies.
For example this derivative also follows directly by integrating
the squared translation differences and dividing by $2t$.
Product structure gives $\int\operatorname{tr} C H_t C=\varphi(t)^n$.
Since the heat operator is a contraction, (2) implies, for every
sufficiently small fixed $t>0$,
$$
 \|H_{t/2} B\|_2^2\ge\tfrac12\varphi(t)^n
$$
for large $n$. Choose $t$ so $-\log\varphi(t)<c$.

Decompose the range of $P$ orthogonally into irreducible real
permutation-group modules, with orthogonal projections $P_i$.
The number $r$ of summands is polynomially bounded in $n$ for
each fixed matrix size $d$ of $A$. Indeed the corresponding
projections extended by zero are independent elements of the
commutant on the full tensor power. In the tensor basis a commuting
matrix has entries constant on simultaneous permutation orbits of
pairs of words. There are at most $(n+1)^{d^2}$ such orbits, by
counting the occurrences of each of the $d^2$ paired letters.
This argument needs no representation dimension formulas.

For any positive semidefinite matrix $X$ on this range,
$$
 \|X\|_{\rm HS}^2\le r\sum_i\|P_i X P_i\|_{\rm HS}^2.
$$
Indeed, the squared norm of an off-diagonal block is at most
the product of the norms of the two diagonal blocks, by factoring
$X$ as a Gram matrix and applying trace Cauchy–Schwarz.
Apply this pointwise to $H_{t/2}B$, which remains positive semidefinite.
One irreducible compression $B_i=P_i B P_i$ then satisfies
$$
 \int\operatorname{tr}B_i H_t B_i\ge\varphi(t)^n/(2r^2).
$$
It is equivariant on its module, $\|B_i\|_2\le1$, and its integrated
matrix has squared norm at most $e^{-n(D-2\epsilon)}$.
For $s=\varphi(t)^n/(4r^2)$ this gives $Q(B_i)\ge s$ in (2) of
the heat proof.

## Taking limits

By that finite graph bound,
$$
 \Delta_n\le \frac{V_n}{(4\pi)^n}
    \left(\frac{-\log s}{t}\right)^{n/2}
    e^{-n(D-2\epsilon)} s^{-1}.
$$
Stirling gives $n V_n^{2/n}\to2\pi e$. First let $n\to\infty$ at fixed
$\epsilon,t$. The right side to the power $2/n$ tends to
$$
 \frac e{8\pi}\frac{-\log\varphi(t)}{t}\,
       e^{-2(D-2\epsilon)}\varphi(t)^{-2}.
$$
Then send $t\downarrow0$ and finally $\epsilon\downarrow0$.
This proves (1).
