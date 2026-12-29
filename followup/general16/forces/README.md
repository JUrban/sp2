# Contact forces and an equivalent determinant inequality

[Nine-page research draft](forces.pdf) · [LaTeX](forces.tex) · [Initial question](plan.md) · [Method](graph.md) · [Integer tests](graph.py) · [Output](graph.log)

If some packing exceeds Barnes–Wall density, there are periodic counterexamples of arbitrarily long periods satisfying **all** the following conditions.

* The same period torus cannot fit another ball even after rearranging every site. No improvement in count by changing a bounded region is possible once that region fits with the required buffer.
* At every distance threshold from two to four, the only first-order motions with fixed periods and nondecreasing edge lengths are independent translations of whole components. All edges at that threshold support strictly positive balancing forces, with a second moment approaching the identity.
* For every split of the finite set of sites the shortest edges across it positively span all sixteen directions. There are at least seventeen shortest links. In particular every site has at least seventeen **nearest** neighbors at one distance below three. There may still be sites without contacts at two. Each nonsingleton component at any threshold winds in every direction.
* One set of at most $32m+240$ edges on $m$ sites can retain these properties simultaneously for every threshold, including the distances at which components merge.

The choice of periods uses a smooth penalty near a large cube. At an optimum order all pair distances from shortest to longest and maximize the resulting list lexicographically. This gives the conclusion at every threshold without assuming that a densest packing is strictly jammed. See [Connelly, Shen and Smith, Theorems 4.3–4.6](https://arxiv.org/abs/1301.0664) for the classical rigidity and stress results on strict jamming.

## Determinant criterion

For any finite periodic packing let $D$ be the effective quadratic form (1.1) of its contact graph with nonnegative weights of sum one. It is the matrix obtained after eliminating one scalar potential per vertex. Then general optimality is equivalent to $m^2\det D\le2^{-40}$ for all such weighted graphs. One can use integer sums over forests and sets with sixteen extra edges. At most $16m+120$ positively weighted edges suffice for this version. All pairs still have to satisfy the packing constraint.

**No new unconditional upper bound.** The problem reappears in determining which labeled graphs and unused sites are feasible. Proposition 5 shows how sixteen long cycles can support the pressure while arbitrary trees are attached to include all vertices. This example does not have the strong rigidity properties above. The coefficient by coefficient proof attempt on the last page fails even for a graph realized on Barnes–Wall.

## Tests

Run `python -ISB graph.py` from this directory using Python 3.10+ and compare with [graph.log](graph.log). No packages or data files are needed. The script constructs four-orbit representations of Barnes–Wall and a nonlattice [equality example](../../solo16/modular.pdf), identifies all contact edges with their period jumps, and tests both the pressure identities and the weighted determinants by integer arithmetic. For a small graph in two dimensions it compares the sums over subgraphs to the two determinants directly. The mathematical arguments in the paper do not require the script.
