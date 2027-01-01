# Eight phases, counted at contact midpoints

[Six-page proof](unitwindow.pdf) · [TeX](unitwindow.tex) · [One-outer method](../../phasecover.pdf)

Let $B$ be the sixteen-dimensional Barnes–Wall lattice of minimum length two. Among packings on any **eight** of its $256$ translates in $B^*$ the upper center density is at most $1/16$, sharp. Arbitrary occupation is allowed and there is no period assumption. Each finite packing on **seven** translates injects into any given translate with moves of length at most $\sqrt{3}$. Periodic rigidity in this series is proved for [five phases](../../README.md). Arbitrary occupation of the full grid remains open.

The new window sits at a contact midpoint. Count eight for each of the inner positions at squared distance one, one for each of the outer positions at squared distance two. The inner case works everywhere. Outer compatibility becomes a graph test on signed hyperplanes. The binary reduction handles most cases with the [earlier count](../../phasecover.pdf). For the rest the new window works after a suitable orientation and shift, with the grid action justified by the coordinate lemma in [Two forbidden distances](../../../../../sparsegrid/halves/halves.pdf).

## Replay

From this directory with GCC supporting C++20 and Python 3.10 or later, run

~~~sh
bash replay.sh
SANITIZE=1 bash replay.sh
~~~

The [binary scan](scan.cpp) tests 182,417,462 restrictions including overcounting. [Expected log](scan.log). It passes all 12,592 residual configurations to the [standard-library verifier](windows.py), which checks the two placements for each of 77 representatives, the 154 resulting graphs and the actual affine identifications. [Placement data](placements) · [Verifier output](windows.log). The shell script compares both logs. Rebuild the PDF with two passes of pdfLaTeX.

The numerical searches and intermediate files in the parent folder are unnecessary for reproduction.
