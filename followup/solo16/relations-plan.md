# Relations among pairs of short lattice vectors

Aim to improve [the weighted count](star.md) using an obstruction to equality in its angular calculation. In the minimum-one normalization, a fitted relaxation concentrates on lines of length 1, with absolute inner products $0,\theta,1/2$ for $\theta\simeq0.242$. This is incompatible with many representations of the same line at squared length $2-2\theta>1.5$.

## The exact identity

Let $Y$ consist of lines of squared length at most $1+\epsilon$, for a small $\epsilon>0$. For each nonzero line $v$ let $m_v$ count unordered pairs of distinct lines of $Y$ that admit signs with $x+y=v$. A given pair has two outputs, namely $x+y$ and $x-y$, with no further multiplicities. Suppose $m_v\ge2$ and choose two different representations. They share no line. Indeed if $x+y=x+z$ then the representations coincide. If $x+y=-x+z$ then $|z-y|=2|x|\ge2$ implies $\langle z,y\rangle\le -1+\epsilon$. Consequently $|z+y|^2\le4\epsilon<1$ for $\epsilon<1/4$, forcing $z=-y$ and $x=-y$ up to signs, impossible.

Thus $\binom{m_v}2$ counts four distinct lines with a signed zero sum and a distinguished partition into two pairs. For each quadruple with a signed zero sum the signs are unique up to simultaneous negation, since a second signing would give a vanishing proper subsum. If $x+y+z+w=0$, the three partitions give outputs with squared lengths
\[
 A=|x+y|^2,\quad B=|x+z|^2,\quad C=|x+w|^2.
\]
We have $A,B,C\ge1$ and
\[
 A+B+C=|x|^2+|y|^2+|z|^2+|w|^2\in[4,4+4\epsilon].
\]
In particular $\sum_v g(|v|^2)\binom{m_v}2\le0$ whenever $g(A)+g(B)+g(C)\le0$ on this domain.

In the predicted contact-only support a partition with $A=2-2\theta$ could have no second representation. The other two lengths would sum to $2+2\theta<2.5$ and lie in $[1,1+2\theta]$. Only the value 1 is allowed there, giving a contradiction. Then there could be at most 65535 pairs with that angle, since $A<2$ is unique per parity class. An ideal 6-design on the presumed three angles would require over a million.

## First use

Take $g=1$ in a narrow interval $I=[1.5+d,1.56]$ with $4\epsilon<d$, $g=-1$ on $J=[1.22,1.5-d+4\epsilon]$ and zero elsewhere. For each positive partition the larger remaining output is in $J$. There is at most one positive partition per quadruple. The positive count can also be restricted to pairs with $|x|^2+|y|^2\le2+e$ in both representations and $e\le\epsilon$. The larger remaining output then lies in $[1.22,1.5-d+2e]$ and both of its representations have the sum at most $2+2e$.

Add a nonnegative multiple $\lambda$ of this relation to the budget. A pair of short lines $x,y$ represented by $a=|x-y|^2$ in $I$ and $b=|x+y|^2$ pays at most $p(a)$ through $K(r,s,t)+H(b)$, instead of zero. It suffices to check
\[
 J(a)+m p(a)-\lambda\binom m2\le B
\]
for the possible counts $m$. In the negative interval a penalty of $\lambda(M(a)-1)/2$ on each qualifying pair suffices, where $M(a)$ bounds its count. Here $J(a)$ denotes the modified radial function in star.md. The intervals for the relation are below $2-\tau$, so the special short-line budget avoids all other long-line pair charges. The predictions have $m$ around 32 and a small gap in the radial budget near $a=1.516$.

## Bounding the counts

For $v$ fixed, write each pair as $(v+u)/2,(v-u)/2$. The lines $u$ belong to the same parity class as $v$, and $|u|^2\le4+4e-a$. They are almost orthogonal to $v$ since $|v\cdot u|\le 2e$. Their absolute normalized inner products are at most $1-2/(4+4e-a)$. For the projected lines in dimension 15 one can use the slightly larger value $(2+4e-a+4e^2/a)/(4+4e-a-4e^2/a)$, by the pair inequalities and projection. Suitable spherical polynomials include $s^2-h^2$ near $a=1.5$ and $s^2(s^2-h^2)$ further away. These bounds are needed only on the negative side of the relation.
