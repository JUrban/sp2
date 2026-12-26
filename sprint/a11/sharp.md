# Sharp omission counts for containment

The counts $k_0=2,4,5$ in [the incomplete-star theorem](../../geometry/incomplete.md) are **best possible for lattice containment**, even in saturated periodic packings. Use exact contact stars, separation $\sqrt2$ and the theorem's nonempty subset $A$ of packing sites. At $k=k_0+1$ omissions our examples use a common orientation throughout $A$. This leaves the question of larger omission counts for the density conclusion open.

Take the original root lattice $\Lambda$ with the [simple roots and numbering used for its cell](../../geometry/root-cells.md). The table gives a lattice vector $v$ by its simple-root coefficients. In each row $\|v\|^2=4$. Put $y=v/2$. Remove all lattice sites strictly within $\sqrt2$ of $y$ and insert $y$.

| System | $v$ | Deleted | Lost 1 | Lost 3 | Lost $k$ when $k>3$ | $k$ |
|---|---|---:|---:|---:|---:|---:|
| $D_5$ | $(2,2,2,1,1)$ | 10 | 80 | 80 | – | 3 |
| $E_6$ | $(2,2,3,4,3,2)$ | 10 | 240 | 80 | 32 | 5 |
| $E_7$ | $(2,3,4,6,5,4,2)$ | 12 | 528 | 160 | 64 | 6 |

The removed set is exactly
$$
 D=\{0,v\}\cup\{r\in R:\langle r,v\rangle=2\}.
$$
Indeed squared distances to $y$ are integers. No lattice point coincides with $y$ since the lattice is even. A removed site $x$ must have distance one to $y$ and hence norm at most two, with equality only at $v$. The remaining possibilities are zero and the roots, giving the displayed description.

For each remaining lattice site $x$, the lost prescribed contacts are counted by the multiplicity of $x$ in the multiset $D+R$. The table counts sites of each positive multiplicity outside $D$. Thus each remaining site has at least $|R|-k$ prescribed neighbors among remaining sites. [The finite check](sharp.py) forms the multiset directly using integer coordinates.

Repeat the swap at every translate by $10\Lambda$, coloring the remaining lattice sites as $A$. Distinct clusters lie in unit balls about points at least $10\sqrt2$ apart, so a site cannot lose contacts to two clusters. This periodic packing cannot be contained in any isometric copy of $\Lambda$. Indeed $2v,3v$ remain in $A$, so any affine lattice containing them contains $3(2v)-2(3v)=0$, which has distance one to the inserted site $y$.

Finally on the compact torus modulo $10\Lambda$, keep inserting sites at distance at least $\sqrt2$ from all sites until saturated. Disjoint ball volume forces termination. The extra sites are uncolored, so neither the hypotheses on $A$ nor the obstruction to containment changes. Lifting gives the claimed saturated periodic example.

Run `PYTHONPATH=. venv/bin/python sprint/a11/sharp.py` from the repository root. See [the recorded output](sharp.log).
