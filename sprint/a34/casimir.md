# Independent derivation of the transition probabilities

Here is a way to recover (76) of *Ten Advances*, Ch. 2, using the
Casimir operator and a principal minor. The inputs are ordinary highest
weight facts, including the branching rule (74), the vector tensor
product rule in §5.3, the quadratic Casimir formula, and the Weyl dimension
formula. No convention for reduced matrix elements is required.

## Hypotheses and real forms

Let $n\ge 2r+4$, $G=SO(n)$ and $H=SO(n-1)$, with $H$ fixing a unit
vector $o$. Let $W=\mathbb R^n$ and $U=o^\perp$. Use nonnegative integral
highest weights $\lambda=(\lambda_1,\ldots,\lambda_{r+1},0,\ldots)$
for $V$ and $\mu=(\mu_1,\ldots,\mu_r,0,\ldots)$ for $E$ with
$$
\lambda_1\ge\mu_1\ge\lambda_2\ge\cdots\ge\mu_r\ge\lambda_{r+1}\ge0.
$$
Both diagrams have fewer rows than the rank of the respective group.
They are realized as real traceless Young tensors with irreducible
complexification. The last coordinate of each highest weight vanishes,
including for $n=6$, $r=1$. The even-dimensional splitting of middle
degree tensors therefore does not occur. Branching over $\mathbb C$
gives a single copy of $E$ in $V$. Real intertwiner spaces complexify
to the complex intertwiner spaces since equivariance is a real linear
condition. Thus both $\operatorname{Hom}_H(E,V)$ and
$\operatorname{End}_H(E)$ have real dimension one.

For the multiplicities below one only needs the rule for tensoring
**a weight with final coordinate zero** by the vector representation.
In even dimension the candidates are dominant weights obtained by adding
one of $\pm e_l$. In odd dimension the same rule applies here. To see the
latter cancellation in the Weyl character formula, multiply the alternating
numerator by the vector character and sum the alternants of all shifted
weights over the vector weights $0,\pm e_l$. The shift by minus the last
basis vector reflects the last shifted coordinate $1/2$ to $-1/2$,
canceling the term from weight zero. Any shift violating an adjacent
dominance inequality hits a Weyl wall. In even dimension the vector has
no zero weight, and the same adjacent-wall test includes the wall for
the sum of the last two shifted coordinates. Possible nonzero final
coordinates in the even ambient targets cannot contain $E$ by branching.

For a permitted transition $V\to V'$, an isometric intertwiner
$C:V'\to W\otimes V$ exists with multiplicity one. If $\phi:E\to V$
and $\phi':E\to V'$ are isometric intertwiners,
$C^*(o\otimes\phi)=c\phi'$ by multiplicity one. Transport gives (54)
simultaneously for all $x$. Distinct targets have orthogonal images.
For a direct proof of (55), write $C$ in an orthonormal basis of $W$
as maps $C_a:V'\to V$. The reverse map with components $C_a^*$ is
equivariant and $\sum_a C_a C_a^*=(\dim V'/\dim V)I$ by invariance
and trace. Its isometric normalization has contraction coefficient
$\sqrt{\dim V/\dim V'}\,c$, by taking the adjoint of the contraction
between the two copies of $E$. Hence detailed balance holds.

## A principal minor

Take the positive Casimir $\mathcal C_m=-\sum_{a<b}X_{ab}^2$ of
$SO(m)$ for the infinitesimal rotations in coordinate planes. Its value
on weight $\eta$ is $\sum_l\eta_l(\eta_l+m-2l)$, in particular $m-1$
on the vector representation. Define the self-adjoint operator
$$
 B=\tfrac12(\mathcal C_n^{W\otimes V}-\mathcal C_n^W\otimes I
             -I\otimes\mathcal C_n^V)+(n-2)I/2
  =-\sum_{a<b} X_{ab}^W\otimes X_{ab}^V+(n-2)I/2.
$$
It acts by postcomposition on $M=\operatorname{Hom}_H(E,W\otimes V)$,
with inner product $\operatorname{tr}(L^*L')/\dim E$. Put
$$
 h_l=\lambda_l+n/2-l,\qquad g_m=\mu_m+(n-1)/2-m,\qquad
 \rho=n/2-r-1 .
$$
The vector rule and branching give one eigenline for every
$\lambda\pm e_l$ still interlacing $\mu$, with eigenvalue $\pm h_l$
by the Casimir formula. These eigenvalues are all distinct. For the unit
vector $u=o\otimes\phi\in M$, the squared projection onto that line
is $p_{l,\pm}=c^2$ by (54).

The orthogonal complement of $u$ in $M$ is exactly
$\operatorname{Hom}_H(E,U\otimes V)$. Compression of $B$ to this
complement gives the analogous operator for $H$ plus $I/2$, because
each generator involving $o$ has zero compression on $U$. Decompose
$V|_H$ into components of weight $\nu$. The relevant $\nu$ occur in
$U\otimes E$ since $U$ is self-dual. This use of reciprocity avoids
any assumption of a zero tail for $\nu$. Applying the same Casimir
formula with target $\mu$ gives the following list.

| $\nu$ | Condition from branching | Compressed eigenvalue |
|---|---|---|
| $\mu+e_m$, $1\le m\le r$ | $\lambda_m>\mu_m$ | $-g_m-1/2$ |
| $\mu-e_m$, $1\le m\le r$ | $\mu_m>\lambda_{m+1}$ | $g_m-1/2$ |
| $\mu+e_{r+1}$ | $\lambda_{r+1}>0$ | $-\rho$ |

The conditions already ensure dominance. By the cofactor formula for
the inverse, the ratio of the characteristic polynomial of the compression
to that of $B$ on $M$ is
$$
 \langle u,(zI-B)^{-1}u\rangle
 =\sum_{l,\epsilon}\frac{p_{l,\epsilon}}{z-\epsilon h_l}
 =\frac{(z+\rho)\prod_{m=1}^r ((z+1/2)^2-g_m^2)}
             {\prod_{l=1}^{r+1}(z^2-h_l^2)} .
$$
Forbidden targets simply cancel in the displayed quotient. If
$\lambda_m=\mu_m$ then $-h_m=-g_m-1/2$. If
$\mu_m=\lambda_{m+1}$ then $h_{m+1}=g_m-1/2$. If
$\lambda_{r+1}=0$ then $-h_{r+1}=-\rho$. This includes repeated
rows and zero rows. The residue at $z=\epsilon h_l$ is
$$
 \frac{(h_l+\epsilon\rho)
       \prod_m((h_l+\epsilon/2)^2-g_m^2)}
      {2h_l\prod_{q\ne l}(h_l^2-h_q^2)},
$$
which is precisely (76), and the leading term at infinity gives total
mass one. With $r=1$, $\lambda=(i,j)$, $\mu=(k)$,
$h_1^2-h_2^2=(i-j+1)(i+j+n-3)$. Factoring the numerator recovers
all four expressions (81), including the signs on the vertical edges.

## Dimension check

Let $H_m(t)=\binom{m+t-1}t-\binom{m+t-3}{t-2}$, taking the second
term as zero for $t<2$. This is the dimension of degree-$t$ harmonics
on $\mathbb R^m$. Thus $d=H_{n-1}(k)$. In the Weyl dimension formula
for $(i,j)$, separate the factors from coordinates $2,3,\ldots$ to get
$H_{n-2}(j)$. The factors involving coordinate $1$ give $H_n(i)$
except for the pair $(1,2)$, whose changed numerator contributes
$$
 \frac{h_1^2-h_2^2}{h_1^2-(n/2-2)^2}
 =\frac{(i-j+1)(i+j+n-3)}{(i+1)(i+n-3)} .
$$
Multiplying the two harmonic dimensions and this correction gives
exactly the integer formula used in the verifier.
