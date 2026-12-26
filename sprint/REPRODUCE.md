# Replaying the sphere-packing sprint

Start at the **repository root**. The ZIP contains the two pinned external subsets needed by the main verification scripts, a list of commit IDs in `SNAPSHOT.txt`, and a checksum manifest. It also contains experimental code. The scripts named below are the verification path. Numerical optimizers need not be run.

## Quick check

On x86-64 Linux we used Python 3.12.3, the packages below, GCC and G++ 13.3 with C11 and C++17 support, and GMP 6.3.0 with its C++ headers and libraries. On a Debian-family system the system packages include build-essential and libgmp-dev. In the extracted directory use a fresh Python environment.

~~~sh
python3 -m venv venv
. venv/bin/activate
python -m pip install -r sprint/requirements.txt
python -B sprint/replay.py --scope table
python -B sprint/density.py 5 7 11 4096 65536 1000000 4000000000
~~~

The first replay checks archive hashes when present, the table assembly, the comparison with the starting commit, the threshold arithmetic and sample lookups. The [table](results.csv) gives **upper bounds for occupied fraction**. Preserve strings when importing it. Most entries underflow in machine floating point. See [the lookup notes](rates.md) for the analytical tail. Checking the table alone assumes the listed certificates. Use the complete replay to verify their numerical inequalities.

## Complete verification

~~~sh
python -B sprint/replay.py --list
python -B sprint/replay.py --jobs 8 --logs /tmp/sphere-logs
~~~

Pass a new directory for the logs, or omit the option for temporary logs. The command caps BLAS threads per process. Fewer workers reduce CPU and memory use. Allow substantial time, particularly for thousands of medium-dimensional contractions. Use a normal Python interpreter with assertions enabled throughout. All main checks run from local files, with no network access required after setup. The verifiers check mathematical inequalities in integer, rational or directed interval arithmetic. The analytic proofs of the reductions require human review.

A group can be isolated or combined with others by repeating the scope option. For example, the following commands replay just the selected finite table or just the newest contour respectively. The contour command includes the numerical secant packet. See the other groups for earlier estimates that it builds upon.

~~~sh
python -B sprint/replay.py --scope finite --jobs 8
python -B sprint/replay.py --scope secant --scope adaptive --scope review
~~~

| Scope | Numerical content |
|---|---|
| table | Merge, decimal comparisons, rate thresholds and lookup tests |
| five, repriced, six, counts, exterior | Cropped volumes in 5D–7D, counts and exterior fractions |
| shells, neighbors, joint, refit | Cyclic kernels and weighted degrees in 9D–48D |
| compact51, compact | Fourier and angular proofs in 49D–279D |
| integer | 981 high-degree radial witnesses, including both tails and a smaller exclusion radius |
| modal | Scalar angular multipliers and restriction to smaller dimensions |
| contracted | 78 scalar witnesses covering 8,192 dimensions beyond 4,096 |
| blocks | Integer representation vectors and radial bounds through 65,536 |
| uniform, continuation | Scaled representation graphs, interval coefficients and uniform corrections |
| exponent, rational, secant, adaptive, review | Frequency estimates, products, caps, rational packets and contour inequalities |
| window, disc, threshold | Earlier finite thresholds, the short displacement and signed integrals |
| planar, layers | 9D complete-layer estimates and selected equality constructions |
| line, hadamard, four, coupled, fifteen, line_extra | Line layers, including the independent blocks in 14D |
| stars, omissions | Approximate root stars, propagation and counting |
| patches | Local stability, including 26D with vacancies |
| stock, stability | 28D parity families and 4D union volume comparisons |

The split into groups is for scheduling. There are dependencies between proofs. For example, the uniform estimate in small dimensions also uses the blocks table, and the large-dimension transfer uses the bank and kernel inequalities described in the proof. Some older or redundant checks are included as cross-checks. The individual notes specify further audits and experiments.

## Git and external inputs

The Git history contains the local work. For a checkout obtained from the Git bundle, populate the two omitted input directories with these pinned revisions. This step is unnecessary for the ZIP.

~~~sh
git clone https://github.com/alexlegeartis/SpherePackings.git external/alexlegeartis_SpherePackings
git -C external/alexlegeartis_SpherePackings checkout --detach 2c4de7105a1fe291f46628212d1147f56e9aba82
git clone https://github.com/Felpix-Studios/sphere-packing.git external/Felpix-Studios_sphere-packing
git -C external/Felpix-Studios_sphere-packing checkout --detach 7c17998e895690854512d486e44a824a00c4ee59
python package_snapshot.py sphere-packing.zip
~~~

The last step is optional. It exports the committed tree and the replay subsets with a fresh manifest. The program does not include local edits. Experimental searches and paper downloads sometimes use files outside those subsets. In particular older links to the local papers directory refer to separate literature copies. Primary references for the main results are below.

* In 5D and 6D the [Li volume arguments and rational matrices](https://github.com/Felpix-Studios/sphere-packing/tree/7c17998e895690854512d486e44a824a00c4ee59/preprints/D5-D7) supply the initial geometric and algebraic framework. The local verification uses the two original matrix files. The [first verification guide](../REPRODUCE.md) also has the upstream C++ replay instructions. In 7D see [Hesse's geometry, original checks and Fourier bound](https://github.com/janahesse580-star/sphere-packing/tree/cdcbd96729f96af0f2a95ff294624ad380a4825d). The unchanged [coefficient data and attribution](a45/d7/README.md) are included.
* In 9D–279D portions of the verification use the [SpherePackings source and certificate collection](https://github.com/alexlegeartis/SpherePackings/tree/2c4de7105a1fe291f46628212d1147f56e9aba82). The proofs describe which comparisons are new and which numerical inputs have been carried over. The radial arguments use the [Cohn–Elkies theorem](https://arxiv.org/abs/math/0110009).
* The representation method uses [Ten Advances, Chapter 2](https://cdn.openai.com/pdf/ten-proofs-oai.pdf#page=50), with the specific identities listed in [the three-row proof](a35/README.md) and [the residue calculation](a34/casimir.md). The scalar verification in [the multiplier proof](a36/direct.md) is a separate argument. The large-dimension contour work builds on the [Peng and Wu crossing method](https://zenodo.org/records/25408059) and [Tanaka's use of packets](https://hexagonmath.org/pdf/2612.05232v1). The [finite transfer](a55/crossing.md) and [analytic inequalities](lead/adaptive/README.md) describe the replacements used here.
* The 20D layer argument uses a 4D input described in [the layer table](a17/layers.md). For dependencies of other restricted results consult the individual notes. In particular the 4D stability inequality can be read independently of conclusions using the separate cubic-count theorem.

A successful replay means the selected computations pass on the supplied data. It does not validate every external theorem, establish priority, or independently check every argument in prose. The distributed reviews are internal to this experiment.

## Replay record and printable report

The [replay record](verification/README.md) identifies which clean snapshot passed each of the 39 groups. The final two numerical thresholds in the contour proof are also checked in a separate implementation using integer interval arithmetic. The [grid intersection proof](lead/line/rank.md) extends the geometric conclusions using a direct count.

To regenerate the printable report from the repository root, use Pandoc and a TeX installation with pdfLaTeX, AMS, booktabs, fancyhdr, hyperref and the standard graphics packages. The comparison graphic is included. Recreating it with `python sprint/plot.py` additionally requires Matplotlib.

~~~sh
python sprint/typeset.py report-print.tex
pdflatex -interaction=nonstopmode -halt-on-error report-print.tex
pdflatex -interaction=nonstopmode -halt-on-error report-print.tex
~~~

The second pass resolves the page index. The print edition contains selected proofs. Local cross-references in those pages use the corresponding Markdown source indicated at the start of each proof.

