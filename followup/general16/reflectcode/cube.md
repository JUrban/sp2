# The five-translate obstruction

We use the notation of [the reduction](plan.md), now with the full lattice of periods $\Lambda$. Take five translates in the packing, affinely spanning $V=M/\Lambda$. If the rank is below four the difference set fills $V$, so suppose the rank is four. Up to translation the code is
$$
 C=\{f_1,\ldots,f_5\},\qquad \sum_i f_i=0,
$$
where this is the only nontrivial relation. Indeed translate by the sum of the five points. The resulting points span because their pair differences span. The allowed labels are $0$ and $A_{ij}=f_i+f_j$ for $i<j$. All other labels lie in $F=\{f_1,\ldots,f_5\}$. An index-two subspace of allowed labels suffices by the lattice theorem. It exists if even one label of $F$ can be added to the allowed list. Use the kernel of the functional vanishing on that label and taking value one on the remaining four. If all five are needed then no such subspace exists, since five ones sum to one. The target is $\operatorname{covol}(M)\ge5$.

Throughout this note $s_u=|u|^2/4$. The nonzero vectors of $M$ with allowed labels have $s\ge1$. All nonzero vectors have $s\ge\beta$ with $\beta\ge1/4$. Elements of $F$ added in pairs always give allowed labels. Consequently for vectors $x,y$ of labels in $F$ with $x\ne\pm y$ we have $s_x+s_y\ge1$ by parallelogram. In particular at most one pair $\pm x$ lies below $1/2$.

## Refined classes

Fix one class of $M/2M$ and a representative $v$ with label $d\in V$. Call an antipodal pair $\pm u$ in this class a line. Each line has a vertex
$$
 h=[(u-v)/2]\ \in V/\langle d\rangle.
$$
Negation adds $d$ before taking the quotient. For distinct lines at vertices $h,k$ the labels of the inverse pair $(u\pm w)/2$ are $h+k$ and $h+k+d$ using arbitrary lifts and ignoring order. Call the vertices compatible if both labels are allowed. A compatible pair satisfies $s_u+s_w\ge4$. Hence in any class the lines with $s<2$ have pairwise incompatible vertices.

* For $d=0$ the compatibility differences are $0$ and all $A_{ij}$. A set of pairwise incompatible vertices has size at most two because $F$ is sum-free. A pair of short lines has $s_u+s_w\ge4\beta$.
* For $d=A_{12}$, let $e_i=f_1+f_i$ modulo $d$ for $i=3,4,5$. These form a basis, since $f_3+f_4+f_5=0$ modulo $d$ and $f_1$ is independent of every two of these three labels. Compatible differences are zero and the three $e_i$. This is a cube with a loop at each vertex. Differences of weight two lift to one label in $F$ and one allowed, and weight three to two labels in $F$. Thus an independent set contains at most four vertices. If it contains two opposite vertices, it has size two. In a set of size three or four, all distances are two and every pair has $s_u+s_w\ge2+2\beta$.
* In the last case one can orient the lines so that all $(u-w)/2$ have allowed labels. The even-weight subspace of the cube has the lift $\{0,d+f_3,d+f_4,d+f_5\}$, a subspace of allowed labels. The vertices in one parity of the cube lie in a translate of that lift, modulo $d$, so choose the signs accordingly. Then $|u-w|^2\ge16$. For $m$ such lines the variance identity gives $\sum s_u\ge2(m-1)$. Also if $s_u+s_w<3$, then $(u+w)/2$ has parameter below $1/2$. Such pairs form a matching since two pairs sharing a vertex would have different sum labels in $F$.

## Cyclic sums

Use the notation of Section 3 of [the lattice paper](../../solo16/single/single.pdf). Take all lines in $M$ with allowed labels and $s<2$ as inputs. Use only input pairs whose label sum is allowed. Their two outputs have smaller parameter $a$ and larger $b=2(r+s)-a$. When $a<2$ the cyclic triple belongs to one of three types. Write $A$ for a nonzero allowed label.

| Input labels | Output label | Upper bound on number of short companions of the long output |
| --- | --- | --- |
| $0,0$ | $0$ | 1 |
| $0,A$ | $A$ | 1 |
| $A,A$ equal | $0$ | 2 |
| $A,A'$ incident | $A+A'$ | 3 |

Indeed the first two have a companion at the same vertex. This excludes every other compatible companion there or elsewhere. In the last two rows the bound follows respectively from the size-two statement and the three cube neighbors. Rows with the same output label cannot occur together for the same long output. For $A,A'$ incident, a short companion of parameter $a<2\beta$ excludes the two other neighbors. For $A,A$ equal this holds if $a<4\beta-2$. Therefore a nonpositive radial weight of the long output can be shared using the reciprocal of the listed multiplicity, or charged in full in the exceptional ranges. Taking full credit everywhere requires an extra argument.

The triangular partition still works. The three lines of any triangle have allowed labels, and its three unordered pairs recover the triangle since the two output parameters always sum to at least four. Any pair with $a\ge2$ is charged separately. No assumption of closure under halving has been made.

## Search

Optimize two radial polynomials $P_0,P_A$ with corresponding Fourier polynomials $Q_0,Q_A$, each used on every vector of the indicated label, and zero on $F$. Positivity of $Q_0+10Q_A$ and $Q_0-2Q_A$ suffices by finite Fourier inversion. The third character sum $Q_0+2Q_A$ lies between them. Normalize $(Q_0+10Q_A)(0)=5$. Each label has covolume $16\,\operatorname{covol}(M)$, so this normalization gives a lower bound $(\pi/2)^8$ divided by the volume per site.

For each even harmonic use two sets of variables for the radial test, one per allowed label type, and one positive semidefinite matrix on the combined variables. The $A,A$ block in the associated kernel gets multiplier $5/2$ on the same label, $5/4$ on incident labels and zero on disjoint labels. This matrix of multipliers is $5/4$ times the Gram matrix of unoriented edge incidence columns of $K_5$. Every column may be realized with projection one on a common unit vector by using the normalized constant vector. Tensor the incidence columns with the $A$ variables and that common vector with the zero label and the constant. Thus the $0,0$ and $0,A$ blocks are unchanged, and positivity holds. The diagonal must include the same-label factor.

In the notation of the lattice paper the one-line terms $J_0,J_A$ can be capped by the following affine majorants, with nonnegative $b_i,m_i$.

$$
\begin{aligned}
J_0(s)&\le b_0,\qquad J_0(s)\le b_0/2+m_0(2\beta-s),\\
J_A(s)&\le b_A/2,\qquad J_A(s)\le b_A/4+m_A(1+\beta-s).
\end{aligned}
$$

The refined class argument bounds the sum by $4096(b_0+10b_A)$ since each label contains 4096 classes. The numerical search imposes the cyclic condition on the three triangle types and nonpositivity separately on input pairs with $a\ge2$. The results are **sampled only**. At degree 55 with seven radial coefficients, angular degrees up to 12 and a 21-point mesh in each triangle variable the volume estimate was 15.422. A proof needs 16, with margin to verify the inequalities on the full domain. Without the term for the long output, a smaller trial only gave 12.29. The effect of collisions warrants further investigation.
