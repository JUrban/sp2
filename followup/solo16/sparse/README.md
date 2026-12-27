# Rounding and stability in dimension sixteen

[Read the nine-page paper](sparse.pdf) · [LaTeX source](sparse.tex) · [Rank argument](lemma.md)

This research draft extends [the earlier stability theorem](../stability/stability.pdf). It uses the [lattice proof](../lattice/lattice.pdf) and the [gap for even determinants](../gauss/mixed/gap.pdf). All three papers and their checkers accompany this one. The arguments remain open for independent mathematical review.

* A perfect lattice of minimum length 2 and covolume at most **16.11** must be Barnes–Wall up to isometry.
* Suppose all centers of unit balls lie within **0.029** of some full lattice of covolume greater than eight. Then their upper density is at most the Barnes–Wall density even if the occupied sites form a nonperiodic subset. At equality the labelling lattice is isometric to Barnes–Wall. For periodic labellings with periodic displacements, equality also forces all sites to be occupied with constant displacement.
* For two or three distinct translates $L+jt$ in arithmetic progression, with $0\le j<k$, the same sharp density bound and uniqueness up to isometry follow if $\operatorname{dist}(kt,L)\le0.116$ for $k=2$ or $\le0.087$ for $k=3$.

The results leave the general packing problem open. The perfect lattice gap uses the full perfection hypothesis. Arbitrary small dilations or perturbations of Barnes–Wall can give nonperfect lattices arbitrarily close in density.

## Replay

Keep sibling and parent directories in place. The code needs Python 3, NumPy, python-flint and SymPy. The checkers use no mathematical optimization software. For the background papers use the [lattice](../lattice/README.md), [stability](../stability/README.md) and [even determinant](../gauss/mixed/README.md) instructions. For this paper start in the directory containing this file.

~~~sh
sha256sum -c INPUTS.sha256
python -B check.py
python -B crosscheck.py
python -B estimates.py
python -B estimates_cross.py
python -B motion.py
~~~

Both main programs take the default list n r e z h. A single label on the command line selects one record. The two programs check matrix signs and polynomial inequalities on continuous domains using different grids and different arithmetic. The first uses fixed-point lower bounds in the triangle checks, the second uses exact rational transformations with integer polynomials. Both implementations come from this project. The scalar checks use python-flint and Python's fractions respectively. The final script checks the short numerical estimates in the displacement argument. The extra record k uses a higher weight on the harmonic defect and is optional.

## Reproducing the coefficients

The integer files specify the proof inputs. The following commands export them from floating-point solutions for comparison. Numerical rounding in the export can be platform dependent. Run the exact checks on any changed records.

~~~sh
cd search
mkdir -p replay
for a in n r e z h k
do
  python -B export.py "$a" "replay/$a.json"
  cmp "../$a.json" "replay/$a.json" || exit 1
done
~~~

For an optional search install SciPy, CVXPY and CVXOPT as well. Each saved solution includes the grid of cuts. The following examples restart from that grid. They are experiments and may produce different results.

~~~sh
export PYTHONPATH=$(cd ../.. && pwd)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=1
g++ -O3 -march=native -ffast-math -fPIC -shared ../../cyclic/search/kdy.cc -o kdy.so
export IT=16 DENSE=74 EIG=4.e-8 H=.1875 AE=7.e-6 TE=8.e-6 MODE=energy PRICE=.003 DC=16.072 REF=1
INIT=n HARM=0 MODE=count PRICE=6 python -Bu cfind.py 79 7 8 .29 1 2 trial_n
INIT=r HARM=0 MODE=exc PRICE=145 python -Bu cfind.py 79 7 8 .29 1 2 trial_r
INIT=e HARM=0 DENSE=97 AE=1.5e-5 python -Bu cfind.py 79 7 8 .29 1 2 trial_e
INIT=z HARM=3500 python -Bu cfind.py 79 7 8 .29 1 2 trial_z
INIT=h IT=18 DENSE=86 FULL=0 DC=16.14 AE=1.5e-5 TE=1.5e-5 RE=6e-7 PRICE=6 GAP=.625 HARM=0 python -Bu pshift.py 59 6 6 .29 1 2 trial_h
~~~
