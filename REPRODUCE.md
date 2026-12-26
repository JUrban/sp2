# Reproduction and external inputs

**26 December update.** The [second report](sprint/REPORT.md) improves all 4,090 upper bounds in the first table. See the [extended table](sprint/results.csv), [proofs for higher dimensions](sprint/rates.md) and [new verification guide](sprint/REPRODUCE.md). The material below records the earlier sprint.

Use the project root and Python with assertions enabled. The working environment is Python 3.12 with python-flint 0.9.0, SymPy 1.14.0, NumPy 2.5.5, mpmath 1.3.0, pplpy 0.9.0 and C11 and C++17 compilers. HiGHS and SciPy are used in numerical searches. Verification does not require rerunning the searches. Large input repositories, scratch work and the virtual environment are excluded from Git.

The downloadable ZIP includes the pinned replay subset and SHA-256 checksums. With that archive, skip the two Git commands below and use the included input directory. To regenerate this ZIP from both repositories, run **python package_snapshot.py output.zip**. The Git bundle itself contains only local research.

The main input is [SpherePackings](https://github.com/alexlegeartis/SpherePackings/tree/2c4de7105a1fe291f46628212d1147f56e9aba82). For a clean checkout prepare the dependency as follows, omitting steps already satisfied by the workspace.

~~~sh
git clone https://github.com/alexlegeartis/SpherePackings.git external/alexlegeartis_SpherePackings
git -C external/alexlegeartis_SpherePackings checkout --detach 2c4de7105a1fe291f46628212d1147f56e9aba82
python3 -m venv venv
. venv/bin/activate
python -m pip install python-flint==0.9.0 sympy==1.14.0 numpy==2.5.5 mpmath==1.3.0 pplpy==0.9.0
~~~

## Proof replays

To run the checks listed here use **python replay.py --jobs 4**. In the ZIP this also checks SHA256SUMS. For the new high-dimensional argument alone use **python replay.py --scope weighted**. Add **--scope geometry** to include the root configurations and layer checks. The complete run includes local construction tests and the slower cyclic certificates. The separate external mathematical inputs below still apply.

The individual commands are listed for convenience.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python geometry/check_cells.py
python geometry/check_second_shell.py
python geometry/check_defect.py
python geometry/check_boundary.py
python geometry/check_local_rank.py
python geometry/check_incomplete.py
python geometry/check_planar9.py
python geometry/planar10/check.py
python geometry/line13/check.py
python flags/current.py
python bounds/verify.py --jobs 4
python high/verify.py --jobs 4
python beyond/verify.py --jobs 4
python far/certify.py --jobs 4\npython weighted/verify.py\npython weighted/tail.py
python summarize.py
~~~

The commands in bounds, high, beyond, far and weighted/verify.py take optional dimension numbers. The logarithmic weighting proof, including the uniform tail, needs just Python and python-flint. It has no repository dependency. In 51D the full angular replay alone checks 53,227 leaves and takes several minutes. The summary checks witness hashes, every dimension in the release, decimal inequalities and the agreement of the endpoints with archived replay logs. It writes results.csv. To reproduce the report figure install matplotlib and run **python notes/plot.py**. It assumes the mathematical sign checks have been run separately. Proof descriptions in each directory explain the global packing arguments.

For construction and rigidity checks run the following separately.

~~~sh
for check in constructions/kummer26/verify*.py constructions/vardy27/verify*.py
do
  python "$check" || exit 1
done
~~~

## Inputs requiring separate review

* The local theorem on defects invokes the published kissing bounds 45, 78 and 135 in [Bachoc and Vallentin, Table 5.1](https://arxiv.org/pdf/math/0608426#page=15). The crystallization theorem is independent of those bounds. The installed pplpy distribution has package version 0.9.0 even though its Python module reports 0.8.10.

* Dimensions 5 and 6 use Li's cropped-cell estimates. We built and ran [the C++ package](https://github.com/Felpix-Studios/sphere-packing/tree/7c17998e895690854512d486e44a824a00c4ee59/preprints/D5-D7) on Linux with GCC 13.3 and FLINT 3.6. Both full replays and all controls passed. Outputs are in [5D](flags/external/5/endpoint.log) and [6D](flags/external/6/endpoint.log). The 5D proof uses the upper end of the sharper interval printed in the log, rounded up to 0.504437299023206166. This is slightly tighter than the short ceiling string. In a separate copy of the package, with FLINT set up per its README, run these commands using fresh output paths.

~~~sh
sh verify/cpp/build.sh
sh verify/cpp/run_d5_d6.sh 5 /tmp/crop-output-5 2
sh verify/cpp/run_d5_d6.sh 6 /tmp/crop-output-6
~~~

* Dimension 7 uses the [area lemma and local certificates](https://github.com/janahesse580-star/sphere-packing-7d/tree/cdcbd96729f96af0f2a95ff294624ad380a4825d). Our exterior calculation runs in **flags/current.py**. Both Python paths for the underlying preprint were also [replayed successfully](flags/external/7/replay.log), including 102,865 traversal nodes. To reproduce them, use **python -I -B reproduce.py --installed --jobs 2** in that pinned source archive with python-flint 0.9.0. No proof assistant was run. This is a different argument from the pointwise Voronoi claim addressed by the counterexample.
* Dimension 9 uses the [published average count](https://arxiv.org/abs/1206.2608). That numerical proof is cited, with no new replay here.
* The 3-normal-dimension puncturing result uses the 4D density from the supplied [Cohn listing snapshot](https://github.com/alexlegeartis/SpherePackings/tree/2c4de7105a1fe291f46628212d1147f56e9aba82/research/cohn_listing_20261225). The other puncturing cases have direct proofs.
* Additional spherical matrices adapt [Calistra Labs inputs](https://github.com/calistra-labs/calistra-math-proofs/tree/ed6b6ad2b93a44d1bd4b8960de01589a9558e0ce) under the [included license](bounds/caps/LICENSE). Search scripts expect that checkout under external/calistra-labs_calistra-math-proofs. The independent verification uses the C11 checker in the pinned SpherePackings repository. See [the cap workflow](bounds/README.md).

## Typesetting the report

The summary and selected proofs are assembled from the Markdown sources with Pandoc 3.1 and pdfLaTeX. The prebuilt diagram is in notes/comparisons.png. To create the report in a directory of your choice, run the following from the root, replacing the example output directory if needed.

~~~sh
mkdir -p scratch/pdf
python notes/typeset.py scratch/pdf/report.tex
pdflatex -interaction=nonstopmode -halt-on-error -output-directory=scratch/pdf scratch/pdf/report.tex
pdflatex -interaction=nonstopmode -halt-on-error -output-directory=scratch/pdf scratch/pdf/report.tex
~~~
