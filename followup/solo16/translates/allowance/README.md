# Parity classes for three layers

The [seven-page proof](allowance.pdf) and [TeX source](allowance.tex) give a computer-assisted bound for two translates of a full lattice in dimension 16. The same argument applies to three translates in arithmetic progression. The changes from the earlier [two-layer angular test](../translates.pdf) are summarized in [the third-layer note](../third.md) and [the parity argument](method.md).

Use balls of radius one and distinct translates $L,t+L$. The first column is a **lower bound** on $\operatorname{dist}(2t,L)^2/4$. The second column bounds the volume fraction of the two translates.

<!-- rows-begin -->

| Lower bound | Strict upper bound | Certificate | First check | Second check |
| ---: | ---: | --- | --- | --- |
| 0.80865 | 0.014708105456371 | [ap80865.json](ap80865.json) | [log](ap80865.log) | [log](ap80865.cross.log) |
| 0.8087 | 0.014707326578307 | [ap8087.json](ap8087.json) | [log](ap8087.log) | [log](ap8087.cross.log) |
| 0.8088 | 0.014706125089050 | [ap8088.json](ap8088.json) | [log](ap8088.log) | [log](ap8088.cross.log) |
| 0.8089 | 0.014704546697132 | [ap8089.json](ap8089.json) | [log](ap8089.log) | [log](ap8089.cross.log) |
| 0.811 | 0.014671399615390 | [ap811.json](ap811.json) | [log](ap811.log) | [log](ap811.cross.log) |
| 0.814 | 0.014700743402737 | [ap814.json](ap814.json) | [log](ap814.log) | [log](ap814.cross.log) |
| 0.815 | 0.014700977993485 | [ap815.json](ap815.json) | [log](ap815.log) | [log](ap815.cross.log) |
| 0.815 | 0.014700983132482 | [ap815r.json](ap815r.json) | [log](ap815r.log) | [log](ap815r.cross.log) |
| 0.817 | 0.014669115859152 | [ap817.json](ap817.json) | [log](ap817.log) | [log](ap817.cross.log) |
| 0.82 | 0.014616784423703 | [ap820r.json](ap820r.json) | [log](ap820r.log) | [log](ap820r.cross.log) |
| 0.82 | 0.014654794779515 | [ap820.json](ap820.json) | [log](ap820.log) | [log](ap820.cross.log) |
| 0.825 | 0.014565235313199 | [ap825.json](ap825.json) | [log](ap825.log) | [log](ap825.cross.log) |
| 1 | 0.010942184344143 | [ap100.json](ap100.json) | [log](ap100.log) | [log](ap100.cross.log) |
| 1 | 0.010913173899117 | [ap100r.json](ap100r.json) | [log](ap100r.log) | [log](ap100r.cross.log) |
| 1 | 0.010859583783438 | [ap100c.json](ap100c.json) | [log](ap100c.log) | [log](ap100c.cross.log) |
| 1 | 0.010818117288767 | [ap100e.json](ap100e.json) | [log](ap100e.log) | [log](ap100e.cross.log) |
| 1 | 0.010815598927211 | [ap100g.json](ap100g.json) | [log](ap100g.log) | [log](ap100g.cross.log) |
| 1 | 0.010794001333116 | [ap100h.json](ap100h.json) | [log](ap100h.log) | [log](ap100h.cross.log) |

<!-- rows-end -->

The first row excludes an improvement over Barnes–Wall when $\operatorname{dist}(2t,L)^2\ge 3.23460$. When $L,t+L,2t+L$ are three distinct translates and together form a packing, the last row gives the strict upper bound **0.0161910019996740** for the three after multiplication by $3/2$. This leaves a gap to Barnes–Wall. The method makes no claim for arbitrary unions of three translates.

## Reproduce the arithmetic

From this directory use Python 3 with python-flint and NumPy. Keep the parent and sibling directories in place. The command below runs both sign checks for the two records in the paper. Each test is single-threaded. The second program can take around half an hour per input.

~~~sh
python -B replay.py
~~~

[The first program](check_charge.py) uses principal minors, univariate substitutions, Taylor bounds and Bernstein coefficients with downward rounding. [The other program](verify_charge.py) uses Schur complements, a different exponential bound and an independent subdivision. The two programs share the mathematical criterion and were written within the same project. Review is welcome.

Pass certificate stems to [replay.py](replay.py) to select particular inputs, or `--all` for every row. Each replay compares the output to the checked-in logs, ignoring progress lines with elapsed times. Use `--primary` for only the faster sign check. The following command **only** compares record summaries, prints SHA-256 digests and repeats rounding of the floating-point data. It skips both sign checks.

~~~sh
python -B replay.py --all --round --records-only
~~~

The [rounding script](export.py) takes data from [the saved numerical states](../search/). The file `ap815.json` came from an intermediate iterate before the state was saved. It has both sign checks. The slightly weaker `ap815r.json` has the complete numerical state as well. The numerical search and saved states are optional for the proof.

## Optional search

Install SciPy, CVXPY and CVXOPT in addition to the proof dependencies. This example starts a short search from a saved grid. It may return a different proposal on a different machine. A candidate has to pass both sign checks before it is used here.

~~~sh
cd ../search
export PYTHONPATH="$(cd ../.. && pwd):$(cd ../../cyclic/search && pwd)"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
for f in tp tpfast geom ../../cyclic/search/kdy
do
    g++ -O3 -march=native -ffast-math -fPIC -shared "$f.cc" -o "$f.so" || exit 1
done
INIT=ap100r IT=1 EDGE=.006 DENSE=45 NF=4 NZ=3 TAU=.28 NG=3 \
  TE=5.e-5 RE=6.e-7 SE=7.e-6 python -Bu allow.py 1 61 6 6 trial
python -B ../allowance/export.py trial trial.json
python -B ../allowance/check_charge.py trial.json
python -B ../allowance/verify_charge.py trial.json
~~~

For the smallest squared double shift in the table, the [refined search](../search/fixallow.py) also checks a narrower range of negative cosines. After the same compiler steps, the following starts at the saved grid.

~~~sh
INIT=ap80865 IT=1 EDGE=.008 DENSE=45 NF=4 NZ=3 TAU=.248 NG=4 MC=12 \
  TE=3.0e-5 RE=4.5e-7 SE=2.7e-6 REF=1 python -Bu fixallow.py .80865 65 6 6 again
python -B ../allowance/export.py again again.json
~~~
