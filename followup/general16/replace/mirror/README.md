# Any hyperplane reflection and any translation

[Five-page paper](mirror.pdf) · [Source](mirror.tex) · [Starting plan](plan.md) · [Convex hull input](../hull/README.md) · [Related theorem for close rotations](../match/README.md)

Let $L$ be Barnes–Wall of minimum two, $R$ any reflection in a hyperplane through zero, and $t$ any vector. Every packing of unit balls with its centers within $10^{-16}$ of $L\cup(t+RL)$ has upper number density at most $1/16$. The relative orientation may also be composed with a lattice symmetry. **Every nontrivial finite change of $L$ with insertions in this class strictly loses sites.** Neither a common period nor an upper bound on the number of changes is required.

* Both copies can be matched at distances at most $2-10^{-15}$. Read Section 1 for the central idea. The phase $R(p-t)-p$ lives on one affine line. On this line the move to the other copy at a fixed label is a reflection about a fixed point. Tile the line by intervals about such points. The two opposite rules at the ends of the intervals give two perfect matchings. This works directly even for irrational reflections. The limiting argument in the initial plan is unnecessary.
* Section 2 uses the contact moments to get a uniform margin on growing the intervals. Section 3 gives an infinite path of edges, each usable in a matching, from every vertex at distance at least $10^{-9}$ from the other copy. In case of a tie this leaves a displacement covered by Section 4.
* The argument without perturbations is shorter. See the paragraph on other lattices on the last page. For Barnes–Wall the [hull proof](../hull/hull.pdf) supplies the required property including a strict numerical margin. Its two finite checks and the underlying mathematics remain dependencies.
* The arbitrary orientation question for two copies is open here, as is unrestricted density.

Check the rational estimates using the Python standard library. The [calculation](constants.py) verifies the moment constants and margins. It does not check the geometric argument.

~~~sh
python3 -IS constants.py | diff -u constants.log -
~~~
