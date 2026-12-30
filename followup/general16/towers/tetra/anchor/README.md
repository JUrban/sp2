# From part of a graph to a bound on the whole packing

**[Seven-page proof](anchor.pdf)** · [Source](anchor.tex) · [Initial plan](plan.md) · [Larger deletions](deletions.md)

The sharp bound $\pi^8/(16\cdot8!)$ holds under a local graph test at the sites of **one nonempty subset of centers**. All other centers and unmarked pairs are unrestricted apart from packing. Each vertex can have its own labels, frames and test. The tests concern a simple undirected graph of short edges. Merely having enough short edges does not suffice in this argument.

* **At least 2269 neighbors.** Require the prescribed triangles of the axes and signed blocks of some Steiner quadruple system after deleting up to three vectors. Only short lengths are tested.
* **As few as 1952 neighbors.** Keep all axis labels. Permit missing signings on up to twenty blocks, with no pair of coordinates in two such blocks. Require the prescribed triangles and check the lengths of up to five long chords. The initial plan used sixteen chords. The rank argument on page three lets a few antipodal pairs force all the rest.
* **At least 2271 neighbors without labeling.** Use integer projections on thirteen orthogonal unit directions at each vertex and a triangle closure condition.

All tests allow a sufficiently small positive tolerance, with no explicit value claimed. At zero error the entire packing lies in a single copy of the integer grid together with its all-half shift. There is a sharp example with only 1792 of the 4096 centers per period cell in the graph and degree 1952 at every one of them.

## Review and checks

The argument for tests I and II at zero error requires the [polytope bound](../corners/README.md) and no other earlier theorem. One key point is the distinction between 240 or more common neighbors on an axis edge and at most 152 on a block edge. The eight distinguished positions on the latter have at least 51 common-list neighbors when present, against at most 43 at ordinary positions. Transfer the frames across a triangle to recognize even the coordinates outside the support of an edge. Then the polytope bound from the intact blocks alone bounds the covering radius and determines all additions. Test III uses the [projection theorem](../README.md). For positive tolerance the argument uses [local windows](../../../replace/windows/README.md).

With assertions enabled, Python 3.10+ and the standard library, run in Bash

~~~sh
set -eo pipefail
python -ISB examples.py | diff -u examples.log -
(cd ../corners && for f in vertices slice examples; do python -ISB "$f.py" | diff -u "$f.log" -; done)
(cd .. && for f in count examples; do python -ISB "$f.py" | diff -u "$f.log" -; done)
(cd ../../../replace/windows && python -ISB check.py | diff -u check.log -)
~~~

The [new checks](examples.py) build the nonlinear subcode, check its distance enumerator and all 56 resulting deletion patterns, and find five opposite pairs that generate the others in each case. The common-neighbor counts are tested both by set intersections and by signed inner products. These example checks supplement the general proof. This draft and the dependencies await independent human review.

The missing step for unrestricted density is still to force such local structure or pay for its absence.
