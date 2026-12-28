# Actual packings and exact optima with an even ambient lattice

[Integer checks](check.py) · [Output](check.log) · [Eight-site construction](../limit/README.md) · [Radial lemma](../../../solo16/even.md)

Let $\pi:M\to V$ be a surjective binary labeling of a full Euclidean lattice of dimension sixteen. The sites are $\pi^{-1}C$ at separation at least two. Set $A=C+C$, $F=V\setminus A$ and $D=\operatorname{covol}(M)$. The labels $S$ of the nonzero vectors shorter than two belong to $F$. Thus $F$ describes potential exclusions, while $S$ describes actual ones.

**Theorem.** Under the additional assumption that all squared lengths in $M$ are even integers, the minimum volumes per site are as follows. In each row the code spans affinely in the stated binary rank.

| Pattern | Rank | Minimum $D$ | Minimum volume per site |
|---|---:|---:|---:|
| Five affinely independent labels | 4 | 8 | $128/5$ |
| Six affinely independent labels | 5 | 4 | $64/3$ |
| Seven plus two as [here](../rank5/README.md) | 5 | 8 | $256/9$ |

The volume per site is $D|V|/|C|$. Without evenness, there are packings approaching each displayed volume with no subspace of size at least $|C|$ disjoint from $S$. The table does not give lower bounds without evenness.

## The root count

For $s\in F$ let $\Gamma_s$ have vertices $t\in F$ such that $s+t\in F$, joining two vertices if their sum is in $F$. Suppose each $\Gamma_s$ has a proper coloring with at most $c$ colors. The empty graph on no vertices needs zero colors. The following inequality applies to **any** code with even $M$. Write $R$ for the number of signed roots, the vectors of squared length two. Then
$$
   R\le 32(1+c),\qquad D(1+R/32)>\sqrt{255}.
$$

For the first inequality, evenness gives integral inner products by polarization. Fix a root $x$ of label $s$. Any root $y$ with $x\cdot y=1$ has label in $\Gamma_s$ since $x-y$ is a root. Among such $y$, all distinct roots of the same color are orthogonal. Indeed they cannot be antipodes, and if their inner product is $\pm1$ their sum or difference is a root. This is impossible even with repeated labels, since zero is not in $F$. For each color Bessel's inequality applied to $x$ allows at most four such $y$ since each contributes $1/2$ and $|x|^2=2$. The same bound holds for inner product $-1$. The Gram matrix $G$ of the unit root directions has
$$
 R^2\le16\operatorname{tr}(G^2)\le16R(2+8c/4)
$$
by rank and the row estimates. This proves the first assertion. The second follows from the [Gaussian polynomial and Poisson summation in §1](../../../solo16/even.md), with $D$ here the square root of the Gram determinant there. This is the only computer-assisted lemma needed for the lower bounds.

For five and nine labels, the fraction occupied exceeds $1/4$. Thus $F$ is sum-free, since three nonzero exclusions on a plane would limit the occupancy to one per coset. Take $c=0$. Hence $D^2>255/4$ and integrality gives $D^2\ge64$.

For six affinely independent labels use the even subsets of six points under symmetric difference. The allowed labels are zero and the pairs. The full set has empty graph. A four-set $s$, represented by its complementary edge $e$, has as neighbors the four-sets represented by edges disjoint from $e$. These are the six edges on four points. They can be split into a star and the triangle on the other three vertices. In each part all edges meet, so there are no adjacencies there. Take $c=2$. Consequently $D^2>255/16$, hence $D^2\ge16$.

The proof also works with actual $S$ in place of $F$, and with a fractional coloring by giving each independent set its weight in the Bessel estimate. In particular it uses the incidences of the short labels and does not require the classification of integral root systems.

## The five and six examples

Start with the [eight-site model](../limit/README.md) in rank six at its original even metric. Keep $k=5$ or $6$ labels including zero, and replace the ambient lattice by the preimage of their span. Its index is $2^{7-k}$ by affine independence and the original covolume is two. The kernel of the labeling stays unchanged, with covolume $128$. This realizes both displayed minima.

Now use $Q_t$ from the same construction at $0<t\le1/4096$. Every four-set in the new label space, regarded as a sum of four of the original eight labels, still lies outside the original sumset by the unique eight-point dependence. It therefore occurs strictly below length two. For $k=6$ the full six-set equals the deleted pair and stays allowed. For $k=5$ the five four-sets exclude every hyperplane of the rank-four space, since they sum to zero. For $k=6$ any three-space intersects the four-sets. If it contains the full set, adding a pair produces a four-set. Otherwise all seven nonzero elements would be pairwise incident edges, too many. Thus neither of the deformed models has the required packing subspace. The volumes converge to the displayed values by continuity.

## The nine example

Index coordinates by $j\in\mathbb F_2^4$ and take $M=\sqrt2(\mathbb Z^{16}+\mathcal R/2)$ where $\mathcal R$ consists of the truth tables of affine binary functions. Represent the coordinates of a function by zeros and ones. The lattice has covolume $2^8/32=8$. Every code weight is a multiple of eight, so the lattice is even. The only roots are the signed coordinate axes of length $\sqrt2$.

For $x=\sqrt2(z+f/2)$ with $f(j)=s\cdot j+d$ use the label
$$
  (s,\ \sum_j z_j\bmod 2).
$$
It is well-defined and onto. The carries when adding functions have even total because any two supports have even intersection. Use $b=(0,1)$, $c=(8,0)$ and $H=\{(i,0):0\le i<8\}$, writing four-bit vectors as integers. Then $C=H^\times\cup\{b,c\}$ and
$$
 F=\{b,c\}\cup\{(s,1):9\le s\le15\}.
$$
Every root has label $b$, so this is a packing with the claimed volume.

For a perturbation making every excluded label short, write $\chi_s(j)=(-1)^{s\cdot j}$ and set
$$
 w_j=(-1)^{[j=0]}\left(1+\frac{-\chi_8(j)+\sum_{s=9}^{15}\chi_s(j)}{64}\right),\qquad
 Q_t(x)=|x|^2+t(8|x|^2-(w\cdot x)^2).
$$
For $0<t\le 1/100$ the eigenvalues lie in $[0.91,1.08]$, since $|w|^2=16(1+8/64^2)$. Roots stay short and vectors of square at least six stay above four.

On the shell of square four, the two nonzero coordinates of an integral-part vector are $\pm\sqrt2$. These vectors satisfy $(w\cdot x)^2\le 8(9/8)^2<32$. Every other vector has signs divided by $\sqrt2$ on the eight points of an affine hyperplane of nonzero slope $s$. The parity bit in its label counts the minus signs modulo two. The sum of the $|w_j|$ on such a hyperplane is eight for $1\le s\le7$. For $s\ge8$ it is $8\pm1/8$ by character orthogonality. The larger value occurs on the hyperplane missing zero for $s=8$ and on the one containing zero for $9\le s\le15$. To make the absolute signed sum exceed eight all signs must agree with $w$ up to global reversal, because changing even one sign loses at least $2(7/8)$ from the maximum. These choices give precisely label $c$ for $s=8$ and $(s,1)$ for $s>8$. Each such label is realized. Thus a shell vector gets shorter than two only in the desired cases and $S=F$.

A hyperplane disjoint from $F$ would require a functional equal to one on $b,c$ and on $b+c+H^\times$. It would then equal one on every nonzero element of $H$, an impossibility. This proves the last assertion of the theorem.

## Checks

Run from this directory, using standard Python with assertions enabled.

~~~sh
python -ISB check.py
python -ISB ../limit/check.py
python -ISB ../../../solo16/even_check.py
~~~

The first check includes all 8,160 signed vectors on the shell of square four in the nine-site model. The second checks the common perturbation for five and six. The third checks the one-variable radial lemma.
