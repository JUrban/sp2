# Two lifts at quarter distances

Assume first $P\subset U/\sqrt8$ where $U$ is even integral of rank 16 and odd determinant $D$. Write $u=\sqrt8 x$, $Q(u)=|u|^2/2$. Then $d=|x-y|^2=Q(u-v)/4$. Work throughout with one weak sign of $\sin(\pi d/2)$. Take masses in units of 256 times number density.

## Proposed local lemma

Take labels $i=u\bmod2U$ on $V=U/2U$ and join labels $i,j$ when $Q(i-j)$ is odd. Group rejections as in [half](../half/half.pdf) Section 3 once the following bounds are proved. Write $k_i$ for the dimension of the span of differences to adjacent labels. The available mass per label is $2^{16}/\sqrt D$.

For each label $i$, take all first lifts $u\bmod4U$ occurring, writing differences divided by two in $V$. Let $D_i$ denote their direction span. Fix adjacent labels and put $a=i-j$, $d_i'=\dim(D_i+\langle a\rangle)$, and similarly for $j$. I get
$$
          m_i\le 2^{-k_i+d_i'-d_j'}/\sqrt D .
$$
Here the exponents depend on this edge only. They are antisymmetric. This gives $m_i m_j\le 2^{-k_i-k_j}/D$. Taking the smallest exponent correction at each label allows all price estimates of the half case at scale $1/\sqrt D$.

* On a second lift $u\bmod8U$, increments $8v$ change $d$ by $2v\cdot(u-w)\bmod4$ against any site $w$ in a neighboring label. Since $d$ is never even here, all shifts must be orthogonal to the neighboring differences. This costs $k_i$ bits.
* For sites of a fixed first lift, write their changes as $4v$. First separate them into two sets by the bit $v\cdot a$. On one set the changes to $d$ are even against every site in $j$, hence zero modulo four. Subtract the equations at different sites of $j$. Their differences are twice lifts spanning $D_j$, so differences of these $v$ are orthogonal to $D_j+\langle a\rangle$. Thus **each bit** allows at most $2^{16-d_j'}$ second lifts.
* If $a\notin D_i$ the two bits just cost a factor two. If $a\in D_i$, pair first lifts differing by $a$. When both first lifts occur, every cross squared distance is an odd integer because it equals $Q(a')$ for $a'\bmod2U=a$. Thus within each of the two first lifts only one bit passes, by the change by two in squared distance to the other. When only one occurs we can afford both bits. This cancels the extra factor.
* Without the sign constraint internal to the labels, the factor two is real. In the hyperbolic plane over $\mathbb Z/16$, alternating labels $00,11$, exhaustive enumeration allows a cross rectangle of size $16\times8$ out of $64\times64$. Every extremal rectangle violates the internal rule. This predicted the cancellation.

## Next tests

Check the general even lattice via a maximal even extension and a separate treatment of radical lifts. Try to make the two-lift proof inductive at denominators eight and higher. After the first binary selection the inside has half-integral squared distances, so all of the earlier estimates still apply in actual mass. Need stronger joint estimates for the three nested selections.
