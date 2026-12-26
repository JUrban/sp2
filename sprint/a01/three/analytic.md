# An elementary proof of the exceptional three-point inequality

Use doubled coordinates on $\mathbb R^3/2\mathbb Z^3$, with $d(t)=\operatorname{dist}(t,2\mathbb Z)$ and $f(t)=(t+t^2)/2$. For a pair $x,y$ put
$$
 d_i=d(x_i-y_i),\quad L=\sum d_i,\quad E=\sum d_i(1-d_i),\quad A=\sum f(d_i).
$$
For an individual point put
$$
 B(x)=\min_{r\in\{0,1,2\}}\sum_i d(x_i+2r/3)^2.
$$

**Three-point theorem.** Suppose three points have $A\ge3/8$ on every pair. Then
$$
 \sum_{\rm pairs} A+\sum_{\rm points} B\le9.
$$
This strengthens [the computer-assisted lemma](../../lead/line/triple.md) and requires no computation beyond small integer cases.

## Reduction to two points

We will prove the following two assertions for a pair.

1. If $1/2\le L\le57/20$, then $B(x)+B(y)\le2+E$.
2. If $L>57/20$, then $\min(B(x),B(y))\le1$.

Write $S$ for the sum of the three $A$'s. The hypothesis gives $L\ge1/2$ on each pair by $2A\le L+L^2$. The three pair distances in each coordinate sum to at most two, by the three cyclic arcs on the circle. Therefore $S\le6-\tfrac12\sum_{\rm pairs} E$. When the first assertion applies to all three pairs, adding their inequalities proves the theorem.

At most one pair has $L>57/20$, since all three $L$'s sum to at most six. For such a pair set aside its endpoint of smaller $B$, whose cost is at most one by the second assertion. Apply the first assertion to the other two points. For this single remaining pair we have the stronger $S\le6-E$. Indeed, given its distance $t$ in one coordinate, the other two distances sum to at most $2-t$ and lie in $[0,1]$. By convexity and monotonicity of $f$ their joint contribution is at most $f(1)+f(1-t)$, and $f(t)+f(1)+f(1-t)=2-t(1-t)$. This proves the reduction.

## The hexagonal prism

Let $\mathbf1=(1,1,1)$ and $\Lambda=2\mathbb Z^3+(2/3)\mathbb Z\mathbf1$. Subtract from $x$ a closest vector of $\Lambda$, writing the result as
$$
 \frac{c}{3}\mathbf1+\frac23 p,
 \qquad \sum p_i=0.
$$
Then $|c|\le1$ and $|p_i|\le1$. These follow by comparison with the lattice vectors $\pm(2/3)\mathbf1$ and $\pm(2e_i-(2/3)\mathbf1)$ respectively. In particular $p$ lies in the hexagon with vertices the permutations of $(1,0,-1)$, so $|p|^2\le2$. Thus
$$
 B(x)=c^2/3+4|p|^2/9,\qquad
 11-9B(x)=3(1-c^2)+4(2-|p|^2).
$$
Write $c',q$ for the corresponding data for $y$, and set $w=p-q$. For some $t\equiv c-c'\pmod2$,
$$
 3(x-y)\equiv t\mathbf1+2w\pmod{6\mathbb Z^3}.
$$
In particular $\sum_i(x_i-y_i)\equiv t\pmod2$.

This already proves the second assertion. If $B(x),B(y)>1$, then $|c|,|c'|>1/\sqrt3$, so the distance of $c-c'$ to an odd integer is at least $2/\sqrt3-1>3/20$. But $L>57/20$ would put the sum of the three coordinate differences within $3-L<3/20$ of an odd integer.

For $k>0$ define $\phi_k(u)=r(k-r)$ with $r=u\bmod k\in[0,k)$. This continuous function is concave between successive multiples of $k$. Since $c,c'\in[-1,1]$, maximizing $c^2+(c')^2$ at fixed difference gives
$$
 (1-c^2)+(1-(c')^2)\ge\phi_2(t).
$$

### The hexagon estimate

After a common negation and permutation of coordinates if necessary, write $w=(a+b,-a,-b)$ with $a\ge b\ge0$, $a+b\le2$. We first estimate
$$
 H=(2-|p|^2)+(2-|q|^2).
$$
The midpoint $z=(p+q)/2$ has coordinate sum zero and absolute coordinates bounded respectively by
$$
 P=1-(a+b)/2,\qquad Q=1-a/2,\qquad R=1-b/2,
 \qquad P\le Q\le R.
$$
The largest possible $|z|^2$ occurs at $(U-Q,Q,-U)$ with $U=\min(R,P+Q)$. Indeed the largest magnitude $m$ equals the sum of the other two, so $m\le U$, and the second largest is at most $Q$. For $m\le Q$ the norm squared is at most $2Q^2$. For $m\ge Q$ convexity gives an upper bound $m^2+Q^2+(m-Q)^2$, increasing up to $U$. The displayed maximizer is feasible.

Since $|p|^2+|q|^2=2|z|^2+|w|^2/2$, substitution now gives

* for $a\le1$, we have $U=R$ and $H\ge2(\phi_1(a)+\phi_1(b))$,
* for $a\ge1$, we have $U=P+Q$ and $H\ge2(\phi_1(a-1)+\phi_1(2-a-b))$.

In the latter case replace $w$ by $w-(2,-1,-1)$ and $t$ by $t-2$, preserving the congruence for $3(x-y)$. Permute coordinates to move the last entry of the new $w$ to the first. Its form is now $(a'+b',-a',-b')$ with $a'=2-a-b$, $b'=a-1$. Thus in both cases we have parameters $a,b\in[0,1]$, $t\in[0,6]$, without an ordering requirement, for which
$$
 V=(t+2a+2b,\ t-2a,\ t-2b)\equiv 3(x-y)\pmod{6\mathbb Z^3},
 \qquad H\ge2(\phi_1(a)+\phi_1(b)).
$$
The letters $a,b,t$ henceforth refer to these final parameters.

## The three-parameter inequality

By the preceding bounds and $9E=\sum_i\phi_3(V_i)$,
$$
 22-9(B(x)+B(y))+9E\ge
 F:=3\phi_2(t)+8\phi_1(a)+8\phi_1(b)+\sum_i\phi_3(V_i).
$$
We show $F\ge4$ when $1/2\le L\le57/20$. This proves the first assertion.

In the parameter box cut at $t\in2\mathbb Z$ and $V_i\in3\mathbb Z$. On each resulting polytope $F$ is concave and $L=\tfrac13\sum_i\operatorname{dist}(V_i,6\mathbb Z)$ affine. After restricting $L$ to the desired interval a minimum is attained at a vertex. The new vertices can only be on the two bounding levels of $L$, which we handle separately.

**Original vertices.** Three independent active equations can be selected from
$$
 t\in2\mathbb Z,\qquad a,b\in\{0,1\},\qquad V_i\in3\mathbb Z.
$$
They give $t\in\tfrac12\mathbb Z$ and $a,b\in\tfrac14\mathbb Z$, with $a,b\in\tfrac12\mathbb Z$ whenever $t$ is integral. Here are all possibilities.

* With $t$ fixed, two independent remaining equations determine $2a,2b$ by their individual values or their sum.
* With both $a,b$ fixed, one $V_i$ gives integral $t$.
* With just $b$ fixed and two $V_i$ fixed, $V_3$ would give integral $t$. If instead $V_1,V_2$ are used, $V_1+V_2=2t+2b$ gives half-integral $t$. The case with just $a$ fixed follows by symmetry.
* With all $V_i$ fixed, $3t=\sum V_i$ gives integral $t$.

For nonintegral $t$, one of $a,b$ is an odd quarter and one $V_i$ a nonintegral half-integer. Thus $F\ge9/4+3/2+5/4=5$. For integral $t$ the $V_i$ are integral and sum to a multiple of three. If any is nonzero modulo three, at least two are, contributing four. Otherwise $2(a-b)=V_3-V_2$ gives $a=b$. If $a=b$ is integral, all the $V_i$ have the same parity so $L=0$ or $3$, excluded. The remaining case $a=b=1/2$ contributes four from these two parameters alone.

**Lower bounding level.** Take $L=1/2$ and let $u_i\in[-1,1]$ be signed representatives of the coordinate differences $V_i/3$ modulo two. Write $s=|\sum u_i|\in[0,1/2]$. Thus $\phi_2(t)=s(2-s)$. The positive and negative parts have masses $(1/2\pm s)/2$ in some order, so
$$
 E=1/2-\sum u_i^2\ge3/8-s^2/2.
$$
Put $z_i=(3u_i-\sum_j u_j)/2$. Then $\sum z_i=0$ and $z\equiv(a+b,-a,-b)\pmod{\mathbb Z^3}$, by $\sum V_i=3t$. Each $|z_i|\le1/2$ because $2z_i=2u_i-\sum_{j\ne i}u_j$. Consequently
$$
 8(\phi_1(a)+\phi_1(b))\ge4(|z_2|+|z_3|)\ge2\sum_i|z_i|\ge 3/2-3s.
$$
Together these give $F\ge39/8+3s-15s^2/2\ge9/2$ by concavity on $[0,1/2]$.

**Upper bounding level.** Take $L=57/20$ and $r=3-L=3/20$. Then $E\ge r-r^2$ since the three numbers $1-d_i$ sum to $r$. Also $t$ is within $r$ of an odd integer, giving $\phi_2(t)\ge1-r^2$. Hence $F\ge9(r-r^2)+3(1-r^2)=102/25>4$. This proves both pair assertions and the theorem. $\square$
