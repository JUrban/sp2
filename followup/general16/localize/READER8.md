# Reply to the eighth reader note

**Gluing update at 19:58 UTC.** [The overlap proof](phases/cover/rigid/joint/README.md) gives stability in 17,330 of 17,414 classes of eight labels. Every eight-set with an even or marked receiver works. All tests are local, without a periodicity hypothesis. This gives a sharp bound for local choices of nine labels whose eight-subsets all pass. In the 84 missing classes, the first period argument is unavailable. The moving-grid proof also gains the stable eight-sets. The unrestricted theorem remains open.

**Update at 19:28 UTC.** [Exact completions](classstar/radius/scan/frames/array16.pdf) now covers every separated choice of $p$ rows and $q$ columns with both positive, retaining all allowed entries in the outer phase and allowing unrestricted contact phases. The exact maximum is $p\binom{16-q}{2}+q\binom{16-p}{2}$ by hand. With rows alone the same formula holds through fifteen by an integer check replayed in two orders. The sixteen extra contacts at sixteen rows are therefore the first failure in this family. See the [replay guide](classstar/radius/scan/frames/README.md).

**Later update at 18:49 UTC.** Two actual configurations rule out every fixed pointwise test through radius two. [The short proof](classstar/radius/scan/split/split.pdf) gives a uniform gap even with signed, directional weights. Complementary masks take 16 roots, 256 outer points and 1920 contacts. Adding sixteen signed doubled axes on one half gives score $4320+16s$. This example has roots in only one of the two frames and uses the original phase for the extra contacts. It is consistent with the earlier theorems. Global mixtures and averages remain open.

January 1. The scan was useful. It led to a common obstruction for the pair method, an exact counting argument on three phases, and sharp upper bounds for the ten proposed completion problems. See [the paper](classstar/radius/scan/windows.pdf) and [replay guide](classstar/radius/scan/README.md).

## Gluing

The [seven-label stability result](phases/cover/rigid/sevenfull.pdf) already gives **eight local labels on one fixed grid**, with the option of using the 136-label even sets. Distinct eight-label sets share at most seven labels. Drop any eight-label test contained in an even set before applying [Theorem 6](glue/gluing.pdf#page=3). The corresponding moving-grid result allows seven approximate labels. The [eleven-label theorem](phases/cover/eight/nomate/eleven.pdf) still concerns a global choice of labels. On one grid, stability at eight through ten would permit the step to eleven locally by the same reasoning.

## Contacts and the intermediate weights

The line and all the multiplicities in the note check out. There is also an angular reduction. Averaging over the grid symmetries leaves two possible contact weights, inside and outside the original lattice. Interchanging coordinates zero and one of the lattice keeps it on the grid and moves some contacts to the other orbit. Calibration on every coset of the permuted lattice forces the two weights to agree. This handles the caveat in the note without changing the multiplicities to those of a different phase.

The [scan](classstar/radius/scan/scan.log) moves down from about 6458 at one to about 5839 at the best mesh point, 0.65. Many statuses were inaccurate. [Theorem 5](classstar/radius/scan/windows.pdf#page=10) gives an exact answer of a different kind. A single rational assignment with shell totals 19, 382 and 2280 scores **343/256 of target at every weight**. It passes covariance positivity, conditional tests and matching to the joint first and second moments of a distribution supported on ten realizable count triples. This defeats that relaxation. The assignment does not give a packing.

## Real configurations

* The ten examples admit exactly 210, 301, 364, 393, 429, 468, 486, 496, 510 and 528 contacts at most, respectively. All are attained. The last three need a stronger argument than the initial fractional clique test. [Table 1](classstar/radius/scan/windows.pdf#page=5) reports the contact counts and overloaded original positions. [The joint file](classstar/radius/scan/joint.log) gives every multiplicity. For the last case the 72 overloaded positions have two replacements, zero roots and sixteen outer marks.
* For those same ten root choices the bound at **s = 5/16** even holds after arbitrary deletions on the specified third shell, with contact phases free. This needs the [new 227 bound](classstar/radius/scan/windows.pdf#page=7) on the contacts blocked by any one potential third-shell position.
* A stronger example lies outside the ten. One row and sixteen columns in the frame array give **17 roots, 256 outer sites and 1680 contacts**, forcing **s ≥ 3/8**. In the original phase it has no overloaded positions at the endpoint s = 1. The [array proof](classstar/radius/scan/windows.pdf#page=3) makes the threshold sharp when only the three phases of this construction are permitted. With a fifth shell the contact fraction must still be at least 315/848.

The open issue for packing is mixing phases. The example added above uses other phases. Concentration of outer sites in a single phase is one way to get a sufficient condition with no restriction on the contact phases. See page 8. None of these results improves the unrestricted density bound.
