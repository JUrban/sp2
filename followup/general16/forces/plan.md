# Can we choose a hypothetical counterexample with positive equilibrium forces everywhere?

December 29, 20:51 UTC. The [saturated family](../defect/cardinal/prob/sites/frame/README.md) shows that the interpolation charge alone misses some positive signed costs even if the packing cannot be enlarged by one ball. The examples can be shortened by moving whole layers. Test stronger conditions at density maximizers. I want a reduction with no lower bound on ordinary contact counts assumed, including at sites that might have no contacts at all.

## The selection

Use a large torus with period matrix $B$ close to $L I$. Maximize number density over the number of sites, positions and periods, with a small smooth shape penalty that is zero on $L I$. The density supremum over all packings is approximated on cubes with loss $O(L^{-1})$ by translating a large box over the packing and clipping it. Thus the loss in scale, shape and pressure should go to zero even with a fixed penalty coefficient. This gives periods escaping to infinity, saturation and no profitable change in any region of diameter less than a fixed fraction of $L$, preserving the period. If the goal is only a single counterexample with exact isotropy, use an optimizer for a fixed number of orbits and vary periods freely.

Choose as few ordinary contacts as possible in the first version. Then a first-order motion with nondecreasing contact lengths and nonincreasing first variation of the penalized log volume is impossible except for rigid translations of the contact components. Use the actual linear motion and strict concavity in the symmetric change of periods. Any contact first preserved but then opened would contradict minimality. By duality we obtain a force on every contact. Components with at least two vertices span all winding directions by testing displacements normal to the winding span and using equilibrium. This leaves an unknown number of isolated vertices.

## Handling isolated sites

Take a second selection among the original optimizers. Maximize $\sum r_i^2$ with radii $r_i\ge1$ allowed to increase at fixed positions as well as over choices of the original optimizer. Then minimize the number of enlarged contacts. Unit saturation gives $r_i<2$ by splitting. The first-order test with periods fixed gives positive forces on every enlarged contact, with total force $r_i$ at enlarged sites and strictly greater than one at the others. Every vertex belongs to a full-dimensional component. A separate pressure for the variable periods should still be supported on the actual unit contacts but might miss some of them.

A stronger goal is to select supports with a few comparable forces in enough directions. Other possibilities are quantitative lower bounds on the number of ordinary contacts per cell, bounds on the number and mutual positions of enlarged sites, and a way to charge positive modular cost to holes in this setting.

## Background

* [Connelly, Shen and Smith, Ball Packings with Periodic Constraints](https://arxiv.org/abs/1301.0664) give equilibrium and rigidity tests for strict jamming, discuss larger periods and prove finiteness results. Check their precision before making any novelty claim.
* [Schürmann](https://arxiv.org/abs/0808.2013) and [Andreanov and Kallus](https://arxiv.org/abs/1704.08156) treat periodic extremality via forms and the active constraints. [Schürmann on strict periodic extremality](https://arxiv.org/abs/1211.5534) distinguishes floating and nonfloating lattices.
* The weighted harmonic embedding of a periodic graph has a variational characterization. Look for an equivalent graph criterion using the determinant of its effective quadratic form. A restatement of standard rigidity for a connected packing would be of limited use. The key issue is the freedom to choose an optimizing packing that meets additional hypotheses even with arbitrarily many movable sites.
