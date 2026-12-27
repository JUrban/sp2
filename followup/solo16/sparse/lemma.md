# Rounding with a sparse set of conflicting pairings

Use the notation of [the lattice paper](../lattice/lattice.pdf). For each line with $s_x=1+u_x<19/16$ choose one representative $x$ and a nearest dual vector $q_x$. Write $d_x=|x-q_x|$. Let $G$ consist of the lines satisfying
\[
 d_x<h(1-cu_x),\qquad 4u_x+2\sqrt{1+u_x}\,d_x<1.
\]
We use $h=7/25$ and $c=2/3$ in the first example. Every $x\in G$ has $x\cdot q_x=4$.

## Lemma

Suppose an integer $m\ge1$ satisfies, with $a=\sqrt{2+2/m}$,
\[
 0<c\le1,\qquad c\ge 1/a,\qquad h(2+a)\le1.
\]
Call a line in $G$ isolated if $x\cdot q_y=q_x\cdot y$ for all $y\in G$. If the isolated lines span a subspace of dimension $r$, then at most $2(16-r)(m-1)$ lines of $G$ are nonisolated. In particular with $h=7/25$, $c=2/3$ one can take $m=5$. If the isolated lines span dimension 15, at most eight lines are nonisolated, and if they span dimension 16 there are no conflicts at all.

## Proof

Fix $x\in G$. If it conflicts with $m$ other lines choose representatives $y_i$ of them, changing the sign of the corresponding $q_{y_i}$ with $y_i$, so that
\[
  1\le x\cdot q_{y_i}-q_x\cdot y_i
  =(x-q_x)\cdot y_i - x\cdot(y_i-q_{y_i}).
\]
Here we used integrality. Put $b=\sum_i u_{y_i}/m$ and $\bar y=\sum_i y_i/m$. Since $|y_i-y_j|\ge2$ for distinct lines,
\[
 |\bar y|^2
  =m^{-1}\sum_i|y_i|^2-m^{-2}\sum_{i<j}|y_i-y_j|^2
  \le 2+2/m+4b .
\]
Averaging and applying Cauchy--Schwarz gives
\[
 1<h\big[(1-cu_x)(a+2b/a)+(2+u_x)(1-cb)\big]
 \le h(2+a).
\]
We used $\sqrt{a^2+4b}\le a+2b/a$ and $2\sqrt{1+u_x}\le2+u_x$. The coefficients of $b,u_x,u_x b$ in the bracket are nonpositive. This is a contradiction.

The conflict matrix with entries $x\cdot q_y-q_x\cdot y$ is the matrix of the standard symplectic form on pairs $(x,q_x)$ in $\mathbb R^{32}$. Take $r$ isolated lines with independent first coordinates. Their pairs span an isotropic space $U$ of dimension $r$, and all the pairs belong to its symplectic orthogonal $U^\perp$. The matrix factors through the quotient $U^\perp/U$ of dimension $32-2r$, so its rank is at most that dimension. The supports of a basis of its rows cover every nonzero column. Each has at most $m-1$ nonzero entries by the first part, which proves the bound.

For the example, $a^2=12/5$, so $a>3/2$ and $a<11/7$ as required.

## Exception cost

At $h=7/25$ we may bound the weight discarded before checking conflicts by
\[
  \sum_x w_x\min\{1,d_x^2/h^2\}+6R.
\]
Indeed failure of the first condition gives $d_x^2/h^2\ge 1-2cu_x$. Failure of the second gives $d_x^2/h^2\ge (1-4u_x)^2/(4h^2(1+u_x))\ge 1-6u_x$. The last inequality follows by expanding the quadratic, which has positive leading coefficient and negative discriminant.

This is a structural lemma. Further estimates on the energy and directional moments are needed to turn any proposed larger covolume range into a theorem.
