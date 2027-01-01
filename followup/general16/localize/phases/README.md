# Arbitrary occupation of an affine plane of four phases

[Eight-page paper](phaseplanes.pdf) · [LaTeX](phaseplanes.tex) · [Geometric checks](planes.py) · [Log](planes.log) · [Discovery notes](plan.md)

Let $B$ be the Barnes–Wall lattice of minimum length two. Select any affine binary plane in $B^*/B$. In the four translates with these labels, any packing has center density at most $1/16$. This covers **any three translates** and any four whose labels sum to zero. There are no period or occupancy restrictions on the bound.

At periodic equality all squared distances are even. Unless the entire plane has even differences, at most two of its phases can occur. Each fixed odd displacement has frequency at most a constant times its length times the relative density loss. For a natural family of squared-distance-five pairs the constant in front of the loss is at most 28, by seven windows with 80 distinct positions in total. The proof gives a boundary allowance and an estimate on how often a large patch fails to match one of the equality patterns.

In the notation of the [whole-cell paper](../turn/README.md), if a finite set uses any two of the 256 phases, the radius-$\sqrt3$ union bound on the **whole grid** holds with a positive bonus for the contact deficit. This uses the plane bound after adding a third phase.

## Where to look

* Section 2 recalls the integral scale and binary frame arithmetic from the [wall paper](../walls/walls.pdf). The designation of an odd distance uses the original scale throughout.
* Section 3 uses cliques with varying corners, and the root window for the all-even plane.
* Section 4 derives a 40-vertex graph with adjacency eigenvalues 12, 2 and −4. Varying corners on its bipartite double cover forces occupation to be constant along a generating set.
* Sections 5.1–5.3 handle the hyperbolic plane without an exclusion clique. Seven cube counts exclude an extra family of pairs. Rectangle counts then give a mixed difference equation, and boundedness turns it into common periods. The shorter direct proof supersedes the part of [the exploration](explore.py) relying on secondary scores.
* Section 6 proves stability by local recognition, applies it to odd pairs and connects the result to the finite union in the fourth reader memo.

## Replay

The proof is by hand. Rebuild the PDF with two passes of pdfLaTeX. For optional exact checks use Python 3.10+ and the standard library.

~~~sh
python3 -ISB planes.py | diff -u planes.log -
~~~

The script checks every subset of one cube, the coordinates of the seven overlapping cubes, the complementary frame residues, the signed-axis counts and all 512 forty-vertex graphs in an example plane. For those graphs it checks the integer identity $A^2=8I-2A+4J$. The paper proves the spectrum for every such plane by moments and rank.
