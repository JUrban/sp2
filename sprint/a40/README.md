# Independent audit of the three-row Gaussian estimate

I checked [the cap proof](../a26/three.md) through `0166a9e`, its
[packet argument](../a26/README.md) and the [gamma conversion](../a32/improvements.md)
through `1673497`. The two threshold pairs work, including
$q\ge .6366197$, $D\ge3.87318$, $1\le |z|\le D$ from $m=n/2\ge10^{24}$.
The argument applies equally to odd and even $n$. I found no flaw
affecting the claimed bound. The only minor exception to a general
auxiliary proof is the one-vertex grid discussed below.

The checks are analytic with separate interval computations in
[packet.py](packet.py). Run from the repository root with

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
taskset -c 2 venv/bin/python -B sprint/a40/packet.py
~~~

## Tensor calculation

Write $N=n+1$ and $r=\lfloor N/2\rfloor$. Use complex representations
and the trace inner product on multiplicity spaces divided by the
dimension of the source. These are tensor weights of $SO(N)$ with many
trailing zeros. In particular, even in type D the last coordinate is
zero and there is no pair of representations to separate by a sign.

I used the following consequences of standard highest-weight theory.

1. For a tensor weight $a$ with at most four rows the alternating
   numerator of the character is the determinant of
   $t_j^{a_i+\rho_i}\mp t_j^{-a_i-\rho_i}$, with minus for odd
   dimension, plus for even dimension and $\rho_i=N/2-i$. A common
   factor of two cancels for even dimension. Multiplying by the
   vector character shifts a row by either sign. Shifts in the
   zero tail vanish by repeated rows except the first zero's upward
   shift and the very last downward shift. The latter either repeats
   the penultimate row in type D or cancels the extra character term
   in type B. Thus with three long separated rows there are six shifts
   and the new fourth row. This calculation works in either parity.
2. Downward branching gives one copy for every interlacing weight.
   In the odd-to-even direction, with exponents $a_i+r-i+1/2$,
   sum the even rows from $a_{i+1}$ to $a_i$. Multiplying columns by
   $t^{1/2}-t^{-1/2}$ gives consecutive differences of the original
   rows and twice the last row. In the even-to-odd direction set one
   variable to 1, difference consecutive rows and expand on that
   column. Dividing the remaining columns by the same factor gives
   the sum over interlacing odd rows. In each calculation divide by
   the same calculation with weight zero. This also covers a target
   rank one less than the source.
3. For the basis $L_{ab}$ in the cap proof, the invariant form is
   $-\operatorname{tr}(XY)/2$ on the real algebra and the standard
   rotation generators of the torus are orthonormal. The highest
   weight Casimir formula gives $C_N(a)=\sum_i a_i(a_i+N-2i)$,
   agreeing with $N-1$ on vectors.

On $E_\mu$-multiplicity spaces in $\mathbb C^N\otimes V_\lambda$,
the cross term of the tensor Casimir has spectrum
$$
 \frac12\{C_N(\nu)-C_N(\lambda)-(N-1)\}
 =\begin{cases}
 \lambda_i-i+1 & \nu=\lambda+e_i,\\
 -\lambda_i-N+i+1&\nu=\lambda-e_i,\\
 -3 & \nu=\lambda+e_4 .
 \end{cases}
$$
In the first two lines $1\le i\le3$. All seven contain $E_\mu$ by
branching. On deleting the unit vector corresponding to
$e\otimes\phi_\lambda$, compression discards all terms $L_{aN}$
since they map $e^\perp$ to the normal line. For $K=SO(N-1)$
each summand $E_\tau$ of the restriction contributes when the
vector times $E_\mu$ contains it, by self-duality of the vector.
There is no fourth row in $\tau$ by interlacing with $\lambda$.
The compressed spectrum is therefore
$$
 \frac12\{C_{N-1}(\mu)-C_{N-1}(\tau)-(N-2)\}
 =\begin{cases}
 \mu_i-i & \tau=\mu-e_i,\\
 -\mu_i-N+i+1&\tau=\mu+e_i .
 \end{cases}
$$
In decreasing order the entries are
$d_1^+,r_1^+,d_2^+,r_2^+,d_3^+,r_3^+,d_0,r_3^-,d_3^-,r_2^-,d_2^-,r_1^-,d_1^-$.
The cofactor for the deleted row and column of the resolvent thus
has positive residues. Their interpretation as squared norms follows
by expanding the resolvent in orthogonal spectral projections.
In particular no uncomputed reduced matrix element or multiplicity
factor is required. Each directed edge embedding can be phased
independently, as there is no use of its reverse as its adjoint.

## Trace and entropy

Let $w$ be the positive left Perron vector of $p$ and $q_P$ its root.
For the positive top eigenvector $v$ of the symmetric matrix $B$,
pairing directed edges in $q_P\sum v_i^2$ gives $q_P\ge\lambda_{\max}(B)$
by ordinary AM–GM. Orthogonality of inequivalent tensor submodules for
fixed source weight and the left eigenvector identity give $U^*U=I$.
The coefficient of $\phi_{\nu,x}$ in $U^*(x\otimes\Psi_x)$ is exactly
$$
 \frac{\sum_\lambda p_{\lambda\nu}w_\lambda}
 {\sqrt{q_P w_\nu\sum_\lambda w_\lambda}}
 =\sqrt{q_P w_\nu/\sum_\lambda w_\lambda}.
$$
Equivariance gives this at every $x$ for any common choice of rotation
for its blocks. Right multiplication by $\Psi_x^*$ and summation
justify the Hilbert–Schmidt comparison. Trace products of orthogonal
projections are nonnegative, so with $d=\dim E_\mu$, $k$ points and
$V=\oplus V_\lambda$ one gets
$(1-s)kd\ge(q_P-s)(kd)^2/\dim V$. A one-vertex grid has $q_P=0$,
so in that vacuous or negative-$s$ case replace the contraction step
by nonnegativity of the first squared norm. All actual intervals have
many vertices and $s>0$.

For the dimensions, in the Weyl product set all later rows to zero
successively for each initial index $i$. The resulting product is
$\prod_i h_{\xi_i}(N-2i+2)$ for the source, likewise with $N-1$ for
the target. Each required pair correction is $1-A_j/(A_i+\rho_i^2-\rho_j^2)$
with $A_j=\xi_j^2+2\rho_j\xi_j$. It lies in $[1/2,1]$ for the target
because $\mu_i\ge2\mu_j$. For $h_j(d)$ the harmonic dimension formula
gives the lower binomial $\binom{d+j-2}j$ and the upper $\binom{d+j}j$.
For the lower estimate put $l=N-2i-1$, $j=\lfloor b_iN\rfloor$.
The modal binomial mass at parameter $j/(l+j)$ is at least $1/(2N)$.
The exponent satisfies
$$
 l H(j/l)\ge (N-7)H(b_i-1/N)\ge N H(b_i)-7 H(b_i)-15 .
$$
For the upper estimate use $d\le N$ and monotonicity of $H$.
This verifies the powers, offsets, and $72$ exponent allowance.

The interval script computes **signed** cofactor residues with
independent radii $5.1\cdot10^{-15}$ on each scaled spectral value.
This covers every floor, location and reverse edge. It even covers
the separate $10^{-14}$ difference allowances, since interval
operations overestimate each factor independently. The following
lower bounds summarize the calculation. The last column subtracts
$10^{-9}$ for the entire entropy overhead.

| Cap $R$ | Spectral bound minus $s$ | $1+\log R+\delta-2\sum(H(a_i)-H(b_i))-10^{-9}$ |
|---:|---:|---:|
| .750 | $6.74\cdot10^{-8}$ | $3.28\cdot10^{-5}$ |
| .880 | $4.49\cdot10^{-8}$ | $9.62\cdot10^{-7}$ |
| .901 | $5.00\cdot10^{-8}$ | $3.23\cdot10^{-7}$ |
| .907 | $4.21\cdot10^{-8}$ | $8.03\cdot10^{-8}$ |

## Independent replacement for the classical finite bound

One can dispense with Jacobi zero and Sturm estimates for all the
remaining small-radius inputs. Use the same trace lemma with trivial
$K$-type and one nonzero row $i$. Of the three summands in the
tensor product, only degrees $i\pm1$ contain a trivial $K$-type.
Compression has a single eigenvalue $-(N-2)$ coming from the $K$ vector.
Thus
$$
 p^+_i=\frac{i+N-2}{2i+N-2},\quad
 p^-_i=\frac i{2i+N-2},\quad
 B_{i,i+1}^2=\frac{(i+N-2)(i+1)}{(2i+N-2)(2i+N)} .
$$
For $0\le s\le .93$, let $u=((1-s^2)^{-1/2}-1)/2$,
$g(t)=2\sqrt{t(1+t)}/(1+2t)$, $a=10^{-9}$, and use the last
$W=10^6$ integers up to $\lfloor (u+a)N\rfloor$.
Here $g(u)=s$, $u+a<.87$, and $g'(t)> .1$ for $0<t\le.87$.
For every edge $t=(i-2)/N>u+a/2$, and
$$
 2B_{i,i+1}\ge\frac{g(t)}{1+4/N}.
$$
The sine trial vector thus gives a spectral gap over $s$ of at least
$.1a/2-5/W^2-4/N>10^{-11}$. The trace bound is at most
$10^{11}W\exp(N H(u+a))$. Concavity gives
$H(u+a)\le H(u)+H(a)$, so the resulting bound is
$\exp(m(2H(u)+10^{-7}))$ for all stated dimensions.
For the earlier nontrivial one-row input the same cofactor calculation
has full spectrum $i,-i-N+2,-1$ and compressed spectrum
$J-1,-J-N+2$. Multiplication of the opposite edge residues gives
the stated path entry in the packet argument. Both one-row tests
are included in the script.
