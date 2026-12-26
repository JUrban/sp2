# Second sprint, 26 December 2026

[Report](REPORT.md) · [65,530 individual bounds](results.csv) · [Higher dimensions](rates.md) · [Reproduction and dependencies](REPRODUCE.md)

This page is the chronological research log. Use the report for the final results.

Starting commit 59c8f90. Work began 01:30 UTC. Aim to finish research by 06:00 and verification by 06:15 UTC. The user authorizes up to 60 Astra workers, 20 CPU cores, 40 GB RAM and 600 GB storage. Use no Lean. The initial group of three is complete. On resumption the environment exposed 61 concurrent slots. To keep within the compute budget, group 2 has 16 workers with one core and at most 1.8 GB each, plus four cores for the lead. Workers log their own results under numbered directories and commit by path. Retain the prior main table until a new endpoint survives replay.

## Evidence standard

An unrestricted exact result comes first. Next come rigorous improvements on the prior unrestricted bounds, sharp theorems under substantial geometric hypotheses, and precise obstructions. A solver objective or an unverified preprint cannot certify an endpoint. Separate the new research from prior results in the pinned workspace. Prefer independent checks before promotion. Reject a route when it meets a counterexample and reuse the witness to test subsequent ideas.

## Research lanes

| Worker | Subject | Result |
|---|---|---|
| a01 | D7 layer density in 9D, without a local gap hypothesis | local two-color criterion and rotation bound, unrestricted layer question open |
| a02 | Sharper low-dimensional flag transfer in 5D and 6D | both improved and replayed |
| a03 | Continuous Levenshtein angle in the weighted projection | 3,878 improved versus main table, replay passed |
| a04 | Weighted Gaussian arc and shorter interpolation | sheared packets at ratio 2.4156 |
| a05 | 7D flag transfer | 7D below 0.316173759 |
| a06 | Angular multipliers for projection | 4,000 rows checked plus uniform theorems |
| a07 | General D7 layer shifts in 9D | 25/24 verified, hull corrected with a46 |
| a08 | 4D single cell bound | .181 deficit coefficient |
| a09 | Shell weights in 9D–48D | 39 verified improvements |
| a10 | Uniform Kummer supercell rigidity | patch criteria with explicit radii |
| a11 | Sharpness of incomplete-star thresholds | 36, 66, 118 approximate selected neighbors |
| a12 | Quantitative saddle descent | vertical and curvature bounds |
| a13 | General complex packets at smaller heights | operator transfer and curved interpolation |
| a14 | Optimizing the contour tilt | slit lowered to 2.49545 |
| a15 | Effective Peng–Wu error terms | finite dual and reconstruction |
| a16 | Lower constructions in 26D–40D | 28D nonlinear stocks |
| a17 | Layers in 14D–23D | sharp restricted results |
| a18 | Compact profiles in 49D–279D | generation and verification |
| a19 | Further 5D and 6D centroid gains | 5D and 6D improved |
| a20 | Initial exponent proof review | no gap found |
| a21 | Poisson tilt review | no gap found |
| a22 | Angular packet input review | entropy calculation repaired |
| a23 | Fixed-power multiplier review | degree asymptotic and path estimate |
| a24 | Slit proof review | no gap found in initial range |
| a25 | Effective dual envelope review | no gap found |
| a26 | Three-row cap estimates | finite cap bounds |
| a27 | Angular tail review | additional variational work |
| a28 | Finite table verification | 12,000 rows cross-checked including baseline |
| a29 | 7D verification | reviewed first version |
| a30 | Kernel checks | independent replay |
| a31 | 5D counting and fourth-order terms | proposed improvement with a19 |
| a32 | Localized gamma margins | sharper threshold |
| a33 | Gaussian shear | new two-variable identity |
| a34 | Representation graph audit | simpler variational proof and radial gain |
| a35 | Three-row graph | finite search |
| a36 | Graph projection | radial gains using expanded kernels |
| a37 | Packet phase | Laguerre correction |
| a38 | Sheared packets | opposite corners at 2.40056 |
| a39 | 5D–7D review | latest flags |
| a40 | Three-row review | representation and analytic inputs |
| a41 | Low slit | bank and descent |
| a42 | Shear improvement | spectral reweighting |
| a43 | Earlier dual envelope | polynomial bound from m at least 10^14 |
| a44 | 5D review | integer counts |
| a45 | 6D refinement | extension of counting |
| a46 | 9D review | D7 layers and triple constraints |
| a47 | Patch and layer review | local rigidity and sharp families |
| a48 | Incomplete-star review | thresholds |
| a49 | 4D and 28D review | stability and nonlinear stocks |
| a50 | Effective graph estimates | uniform exponent at least .60 |
| a51 | Spectral quartic | 2.0875 ratio from m at least 10^14 |
| a52 | Dual envelope and spectral audit | independent arithmetic |
| a53 | Block graph audit | scaled interpolation improvement |
| a54 | Multiplier audit | uniform Jacobi estimates |
| a55 | Contour audit | further lowering of dimension threshold |
| a56 | Higher-dimensional Laguerre fits | new radial witnesses under test |
| a57 | High-dimensional graph review | averaging and finite rate estimates |
| a58 | Polynomial graph audit | direct Gegenbauer verification |
| a59 | Two-sided contour audit | off-circle spectral packet and boundary estimates |
| a60 | Near half-grid theorem | independent review of local charging and pairing |

## Lead investigation

First priority is to identify sources of slack in the strongest finite upper bounds. Separately, develop a reusable route from structured finite configurations to whole packings. Track the difference between global optimality and local rigidity throughout.

The main asymptotic project is an explicit numerical saving on the LP exponent, following Tanaka and Peng–Wu. Initial packet and tilt estimates are in [lead/exponent](lead/exponent/). Quantitative vertical descent and a shifted reconstruction are independent tasks. Aim for linear saving in the tilt parameter by excluding normalized gaps.

## 02:00 UTC check

First replays of a02, a03 and a05 passed. Later candidates are pending. The initial Gaussian operator proof passed review a20. The major advance since then is a14/slit.md, which uses the entire midline packet range as two branch cuts. a12 gives a sharper conversion, a04 and a13 give stronger packet inputs and a15 has an effective version. Audit those separately before promotion. Try a centered gamma window to simplify the effective dual envelope. It should cost exp(O(m^(1/3))) on the far contour, within the high-energy margin.

Four audit workers share the lead cores, two further reviewers share cores 16 and 17. All research compute remains pinned to the original 20 cores.

## 02:33 UTC triage

Fifty Astra workers have assignments, many completed. For unrestricted results prioritize the new packet shear in a33 with the opposite-corner estimates of a38 and the lower slit proof a14. Investigate the earlier polynomial envelope a43 and independent low-slit route a41. Earlier exponent estimates remain as fallbacks. For finite bounds, the graph method [lead/paths](lead/paths/) now interpolates over dimensions. a34 found a radial factor applicable directly to these blocks. The small pilot through 4096 passed its first replay. The target dimension range is 5 to 65536 except the two solved cases 8 and 24. Use one direct check per endpoint and separate new coverage from changes to the first sprint. A review of the proposed triple hull in a07 flagged a possible missing term, pending resolution by a46.

## 03:05 UTC triage

The merged [finite table](results.csv) at de9e87b includes all 65,530 target dimensions and strictly improves the previous 4,090. Its graph CSV had the exact digest predicted by the independent a53 implementation. All eight groups in the first exported replay passed, including the 51D geometry. Check new 5D and 6D witnesses again when exporting. Await stronger finite tables from a36 and a56 and extra blocks from a35. The three-layer moment needed the [rotation correction](a46/rotation.md), now incorporated.

For the high-dimensional exponent the leading route is [the symmetric contour](lead/spectral/), using a37's product of quadratics. The basic review by a52 passed. The off-circle packet needs a correction to the squared Gaussian width, also applied in a33's optional extension. The new scalar detour passed on 683 intervals. a59 is checking this argument. Test a55's lower dimension threshold and a57's graph cover separately. The remaining Astra assignment is reserved for an independent critic of the assembled results.

For 9D try the [second-neighbor construction](lead/layers/) using the one-pair conditional result of a07 and a46. a07 and a46 have follow-up assignments for the half-grid and general cases. The aim is sharpness for a class broader than the one-pair criterion. In 5D–7D prioritize checking a48's sharp density theorem and its latest incidence improvements.

## 03:30 UTC triage

All sixty Astra workers assigned. The [binary layers theorem](a46/hybrid/binary/) is proved, including periodic equality and a stability result. The lead [near-grid version](lead/layers/tolerance.md) is in review. a46 is localizing the hypotheses, and the next step is to treat rotations with all internal points on a common half-grid. a48's [density theorem](a48/density.md) now uses the stronger incomplete-star estimates of a11.

The fresh archive at 3b64566f replayed all a35 blocks, all singletons and the full 6D audit including the 0.0030905 gain. The [merge](merge.log) at d090f83 adds those plus a36 (full group replay in progress, all singletons passed). New numerical work after that freeze includes a44's integer clique gain, the a35 block refinements and the higher-degree radial fits of a56. Keep revisiting this table prior to release. The binary area and multiplicity checks passed independently in replay 4.

For the magnitude of the high-dimensional saving combine a55's [finite detour](a55/detour.md) and a57's [uniform theorem](a57/uniform.md). The simpler classical packet is available for comparison. Prove stricter constants only if the proof length and audit time are reasonable.

## 03:52 UTC triage

The 03:30 targets have passed full fresh numerical replays. In particular at 08cfbbd all 1,072 singleton and all 916 grouped scalar angular witnesses passed in 1.2 and 21 minutes, respectively. At 67e9547 the 6D degree-eleven witness, full sign audit and latest three-row blocks passed. The exported archive at a489ea6 verifies the [table](results.csv), final 429 radial blocks, 17 singletons and assembly. Additional arithmetic in the same archive can be replayed as needed. The strongest 6D bound now uses the [0.0036138 crop surplus](a44/d6/LIFT.md). Keep a56 and later scalar extensions separate until independently checked.

The [rotated-layer proof](lead/layers/rotation.md) introduced cube classes, opposite classes and a four-label reduction. It has a [periodic classification](a46/rotated/README.md), including a 70-row example with no translation of minimum length. The [local shift theorem](lead/layers/full.md) combining rotations and perturbations also passed a53's first review. The next frontier is to reduce the tests to selected edge types, or prove the general arbitrary-shift result.

The new [radial Laplace packet](a37/improve/) and [displaced poles](lead/paired/) give the proposed unrestricted exponent 0.6044028 from dimension $2\cdot10^{15}$. Replay 7 and reviews by a52, a59 are in progress. a55 is reviewing the wider crossing of a52. a57 is developing the uniform theorem further.

Second assignments among the same sixty researchers include new low-dimensional gains in 5D, 7D and 9D, transfer of scalar angular estimates past dimension 4096, improving the uniform correction, arbitrary 9D layers, and an audit of the D5 incomplete-star improvement to 35. Next priority for the lead is preparing a reproducible snapshot driver and investigating how far the packet estimate can be extended.


## 04:25 UTC triage

The [replay driver](replay.py) covers the merged proof families. The 62,537-dimension a35 replay from compressed integer vectors passed without regenerating the numerical vectors. The snapshot at 9f09d48 verified the contracted polynomial transfer from 4097 to 6400, followed at fa565a0 by the new nested BV3 argument. The [merged table](results.csv) at e2d8f0f includes 9D below 0.19 and 10D below 0.142. The new radial polynomials in a56 and the weighted extensions of the angular method for 13D–48D are in replay. In the next freeze include as many independently checked improvements as possible, then allow time for another replay from the exported snapshot.

The [displaced poles](lead/paired/) passed review after a denominator correction in c8cd811. The [notch modification](a55/wide/notch.md) for lower thresholds passed [independent review](a59/notch/). The [uniform correction](a57/strong/) has reached 2.8375. The [graph method obstruction](a35/beyond/universal.md) now handles arbitrary numbers of rows. These estimates apply to several distinct regimes, so keep their constants and hypotheses separate.

In 14D the [planar rotation theorem](lead/line/) passed review. A [three-dimensional estimate](lead/line/three.md) leaves a denominator-three change of frame. We now have a [sharp joint inequality](lead/line/triple.md) for it with a reproducible 107,872,256-leaf check. The [associated rounding](a17/three/) is being written up. The review and all other frame splits are in a01 and a53. Test combinations of these blocks and the exceptional four-dimensional change of frame next. In 9D the [local theorem](lead/layers/full.md) and [continuous variants](a46/continuous/combined/) permit much more general local conditions. Full arbitrary-shift sharpness is still open.

## 04:55 UTC triage

The [integer radial audit](a30/high/) has now verified every dimension from 280 to 1260, with slightly smaller admissible squared radii. Independent scalar checks also cover all 6,904 contracted dimensions from 4097 to 11000. These two changes are in c4d0d1c. The new contraction range is likely to grow. The latest 5D and 7D estimates passed clean replays, and a32 is checking the 5D reduction. Two export replays are active, one for the entire table at b419b9a and the other for additions since then. Replace the short [neighbor table](neighbors.csv) once the weighted and coupled estimates in 9D to 48D settle.

The [shallow contour](lead/shallow/) and [independent polynomial audit](a52/shallow/) give a strict exponent 0.60440283 from dimension $2\cdot10^{16}$. The 2.0315 packet is promising and still unproved. Test how far a variable bank amplitude can push the gain. At the opposite end of the range the [disk calculation](a55/wide/disc/) gives an explicit exponential improvement from $4\cdot10^9$ and is being replayed.

In 14D the [block result](lead/line/blocks.md) now holds through block size three, with a [size-four extension](a53/four/) for frames excluding Hadamard pairs. The remaining cases are in a17 and a53. In 9D the [nearest-neighbor criterion](a46/continuous/caps/) gives sharpness in a larger class. The [general complete-layer estimate](a07/general2/) is close to sharp. Keep its extra assumptions distinct from unrestricted sphere packing.


## 05:32 UTC triage

The archive at f4ce804 passed the whole replay, including all 8,192 contracted dimensions verified in three disjoint runs. At 1b7cbff all nine additional or changed groups passed, including the last coupled rotations, the new small dimensions and the new interval table. [The independent audit](a49/strong/continuation.md) passes 4,712 subdivisions. The [lookup tool and threshold proof](rates.md) cover the extension through all higher dimensions. The [secant contour](lead/secant/) crosses 0.60440287, with separate [pole](a52/secant/) and [packet](a20/ratio/secant/) reviews. Explore further optimization of the contour before settling the exponent. Revisit 5D and the 9D–12D angular proofs upon their final refinements.

The [14D theorem](a17/rotation/blocks.md) now permits arbitrary independent blocks through size four, with [applications in 15D and 16D](a17/rotation/fifteen/slices.md). The [coupled review](a60/line/coupled/) passes and gives a stronger height gap for exceptional cases. The [9D estimate](a07/general2/) for freely shifted and oriented complete layers is within 0.9 percent of its target. These sharp or near-sharp results are for specified families of packings. No new unrestricted exact solution has emerged.


## Closing review

All sixty research assignments are finished. The [final report](REPORT.md) and [input guide](REPRODUCE.md) supersede earlier exploratory numbers. We selected [65,530 individual bounds](results.csv), with strict improvements in all 4,090 comparisons at 59c8f90. A further [2,356 intervals](lead/continuation/) cover every integer dimension up to 99,999,999. The universal estimates include a correction $2.837n^{1/3}$ to the logarithm and a [strict rate of 0.604402888](lead/adaptive/near.md) from $10^{18}$. Both the new [earlier onset](lead/adaptive/threshold.md) and the shorter displacement passed an independent numerical implementation using integer intervals.

The last geometric extension uses the [ranks of grid intersections](lead/line/rank.md) to allow rotations in more than four dimensions in the sharp layer theorems around 14D. It still requires a hypothesis on the frames. Full arbitrary rotations in 14D and the sharp general 9D layer question remain open. No unrestricted optimum in a previously open dimension is claimed.

All 39 numerical groups have successful archive runs. See the [replay record](verification/) for revisions, group membership and the split of the contracted witnesses. Independent review of the prose proofs and external inputs remains a priority, especially the operator estimates, crossing argument and reductions from local geometry.

