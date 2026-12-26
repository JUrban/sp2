# Eleven common columns in the three-axis split

This reduction concerns five full $D_{13}$ layers at separation $\sqrt2$, in an interval of span strictly below $1/2$. Suppose ten axes are common, and the remaining three have frames $I$ in layers $A=\{0,1,2\}$ and $I-\tfrac23J$ in layers $B=\{3,4\}$, where $J$ is the all-ones matrix. Shifts and heights may vary freely.

Use the [scalar estimate](scalar.md) and its notation. Write $a_{ij}=b_{ij}$ for the cost on edges in the $A$ triangle. These are sums of $g(t)=(t^2+t)/2$ on the varying axes. Mixed costs are **exact** squared distances of doubled differences to $H=2\mathbb Z^3+\tfrac23(1,1,1)\mathbb Z$.

**Conclusion.** In such a configuration each $a_{ij}>10/9$. For each $k\in B$,
$$
 a_{01}+a_{02}+a_{12}+b_{0k}+b_{1k}+b_{2k}>9. \tag{1}
$$
In particular an upper bound of nine for the left side under $a_{ij}>1$ rules out the configuration.

## Weighted rounding

Take the ten edges in the order $01,02,03,04,12,13,14,23,24,34$. A cut vector $c$ is one on the edges crossing a partition into classes of sizes two and three, zero elsewhere. Use every relabeling of each of the following weights $\lambda$.
$$
\begin{array}{rrrrrrrrrr}
0&0&0&0&1&1&1&1&1&1\\
7&3&3&3&3&3&3&2&2&0\\
2&2&2&5&2&2&5&2&2&2\\
11&4&4&3&4&4&3&4&8&8\\
3&1&1&2&1&1&2&1&3&3\\
1&1&2&2&1&2&2&2&2&5\\
2&2&4&4&2&4&4&1&1&6\\
9&9&4&3&9&4&3&16&5&8
\end{array}
$$
For each of our eleven common columns $h$, including the stretched height, let $q_e=f(t_e)$ be the cost at the circular phase difference. The finite check below proves that there is a cut $c_h$ with
$$
 \lambda\cdot q\le\lambda\cdot c_h\qquad\text{for every weight simultaneously}.
$$
Every weight has strictly positive cost on every cut. Thus for $N=\sum_h c_h$ we have
$$
 \lambda\cdot(N+b-8\mathbf1)>0. \tag{2}
$$
Indeed, the scalar estimate and the packing constraints give a weak inequality. If some positively weighted edge has unequal heights, stretching gives strictness. Otherwise the weighted height cost is zero while its rounded cut has positive cost.

Each within-group edge has $b_e\le3$ and the three $A$ costs have sum at most six, by $g(t)\le t$ and the perimeter bound two for a circle of circumference two. For mixed edges $b_e\le11/9$. Hence
$$
 9\lambda\cdot b\le
 27\biggl(\lambda_{34}+\sum_{ij\subset A}\lambda_{ij}
             -\min_{ij\subset A}\lambda_{ij}\biggr)
 +11\sum_{i\in A,\,j\in B}\lambda_{ij}.
$$
Substituting this upper bound in (2) and enumerating the multisets of eleven cuts leaves precisely
$$
 N=(6,6,7,7,6,7,7,7,7,6).
$$
Apply (2) to the weight one on the complete graph on $A\cup\{k\}$, zero elsewhere. This is a relabeling of the first row and gives (1). For the second row, the weighted contribution of $A$ is at most $4(a_{01}-2)$ since the sum of the three $A$ costs is at most six. Edge $34$ has zero weight. The mixed surplus is at most $16\cdot(11/9-1)=32/9$. By (2) we have $a_{01}>10/9$. Permuting $A$ proves the other two bounds.

## Reproduction

Run the following command at the workspace root with NumPy available.

    venv/bin/python sprint/a17/three/check.py

The [checker](check.py) runs the [rational scalar check](check_scalar.py), expands the weights, verifies the count over all multisets, then tests all phase simplices. It uses the [same circle triangulation and two-cut certificates](../line14.md#5-verification-of-the-rounding-lemma) as the parallel-layer proof. The costs here have exactly the same mesh and scaling, the largest coefficient is 16, and no loss test is used. Thus the same signed integer size bounds apply.

| Check | Result |
|---|---:|
| Weights | 225 |
| Multisets | 167960 |
| Survivors | 1 |
| Simplex certified with one cut | 2559230 |
| Simplex certified with two cuts | 740 |
| Simplex certified after splitting | 30 |
| Total simplices | 2560000 |
