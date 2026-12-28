# Symmetric powers for larger grids

The [earlier three-block program](../../last/search/README.md) can be adapted to many equal blocks by permuting the blocks as well as coordinates within each. The four equal blocks of length four have 6,250,000 ordered triangle types before the extra symmetry. Afterwards there are 292,825. For sixteen equal blocks of length one, the corresponding numbers are $10^{16}$ and 2,042,975. These experiments use both grid spacings $1/2$ and $1/\sqrt2$ in the latter case.

* [schur.py](schur.py) and [weights.py](weights.py) construct orthogonal changes of basis on symmetric tensor powers of endomorphisms. Use principal minors for the highest weight polynomials, then lower row weights by the Lie algebra action and orthonormalize at each weight. Carry the resulting combinations to the column action. Permute every weight into sorted order to reuse the same small transforms. The maps are checked for orthogonality. [sym.py](sym.py) assembles the various block multiplicities and [big.py](big.py) applies the transformations at arbitrary block count for the length-one alphabet.
* [powdr.py](powdr.py) applies the three-point search with the extra symmetries. [run.py](run.py) also enumerates the known example, with [log](known.log). [s4.py](s4.py) applies the affine mass conditions at size 4096 and tests particular matrices for four equal blocks.
* [young.py](young.py) is an alternative description with integer polynomials in the entries of the one-block matrices. Use a list of tableaux and sum over distinct row permutations and signed column permutations. [save4.py](save4.py) uses the linear map to express the candidate as sums of squares in this simpler basis. A separate exact check is needed.
* [fast.py](fast.py) and [triage.py](triage.py) test four-block partitions. [planes.py](planes.py) and [fours.py](fours.py) explore subspaces cut out by good labels and generate candidate pair functions.

Run the commands below in this directory. Keep the two parent paths in the Python search path. Dependencies include SciPy, NumPy 2 and python-flint. Numerical behavior can vary.

~~~sh
export PYTHONPATH=../..:../../last/search
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python run.py 4 4 60 100 test 0 warm test
python powdr.py 4 4 4 100 300 2161 p100
python s4.py p100.npz
python save4.py p100.npz candidate.xz
python fours.py 0 1
~~~

This is research code. None of the numerical assertions are part of an exact proof.
The archived four-equal-block matrix comes from iteration 2160 counting from zero, see [exp.log](exp.log). For the pair search, looping over all tasks in a single process can be slow. The unequal cases use the files in the fits directory numbered by concatenating block lengths. The 1,1,5,9 case used the HiGHS interior point option with optimality tolerance 1e-10. The 2,3,5,6 case used [a primal search and projection](minimal.py) instead. The last 59 tasks in the pair search are the subspace checks. Each uses the indicated representative in [the enumeration](planes.py).
