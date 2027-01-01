# A sharp grid theorem in dimension sixteen

**[Proof in seven pages](twocopies.pdf)** · [Source](twocopies.tex) · [Certificate](sharp.json.xz) · [First checker](verify.py) · [Independent check](independent.py) · [Period term](period.py) · [Zeros](zeros.py)

Let $H=D_8^*=\mathbb Z^8\cup(\tfrac12\mathbf 1+\mathbb Z^8)$. Every packing with minimum distance two in a translate of $H\times H$ has upper uniform centre density at most $1/16$, sharp. All periods in $2D_8\times 2D_8$ are forced at periodic equality. A finite inequality charges the mean missing fraction of 224 specified neighbours at $1/2500$ of the relative density. Nonperiodic subsets and odd squared distances of both residues are allowed. The unrestricted problem remains open.

The proof is a two-point Fourier certificate. The squared terms are characters on the frequency torus, and the bound counts displacement orbits in the grid. This is different from counting tuples of packing centres. The orbit signs and positive matrices are checked over the integers. The [obstruction for the smaller family](../plan.md) explains the role of the extra coordinate magnitudes. The theorem does not require the separate lattice optimality claim.

## Verification

Run the following here with Python 3.10+ and assertions enabled. The first three commands need only the standard library. The last of the three includes the first two. Check the additional short-support obstructions from the parent directory.

~~~sh
python3 -ISB verify.py | diff -u verify.log -
python3 -SB period.py | diff -u period.log -
python3 -SB zeros.py | diff -u zeros.log -
(cd .. && python3 -ISB separate.py && python3 -ISB distance.py)
~~~

The second verification uses python-flint. It checks positive definiteness by characteristic polynomials, sums over ordered pairs using a recurrence on the remaining multiplicities, and checks the same quantitative period term. It does not import the first proof checker.

~~~sh
python3 -I independent.py | diff -u independent.log -
~~~

The XZ file is JSON compressed with LZMA. SHA-256 of the compressed bytes is
~~~text
cdc822deff4febc3d6ae1353290a4327cf5fbdff4e82cb0a4c4d9502cd101f45
~~~
The positive matrices have orders through 51. The unique nonzero coefficients up to the grid symmetries comprise 260 orbits through squared length 23. The two checkers return the full orbit sums for further experiments.

## Reconstructing the search

This part is optional. [basis.py](basis.py) builds the larger set of signed sums, including coordinate magnitudes $3/2$ and $2$. [forced.py](forced.py) uses a numerical model of equality on the quotient by twice $D_8$ in each block. This suggests displacement sums to set to zero and subspaces on which the square matrices can be positive definite. The forced subspaces only guide the search. No assumption about the equality model is needed for either checker.

The first run maximizes the margin on that face. The second explicitly reserves a share for the period term. [audit.py](audit.py) mixes the two runs with weight 0.82 on the second and projects the result onto the linear conditions. [exact.py](exact.py) recomputes integer kernels, projects onto their coordinates, rounds and corrects 695 of 11,419 Gram entries by a rational solve. [export.py](export.py) writes signed polynomials and integer matrices. A representative recipe using NumPy, SciPy, Clarabel, highspy and python-flint follows. Solvers, bases of nullspaces and rounding decisions can vary by machine.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONPATH=..:../..
work=$(mktemp -d)
WD=$work/inside python3 forced.py 6
WD=$work/pay PRICE=2e-9 REG=1e-12 python3 forced.py 6
MIX=$work/inside6.npz ALPHA=.82 RAW=$work/raw.npz python3 exact.py $work/pay6.npz
python3 exact.py $work/raw.npz $work/final.npz
python3 export.py $work/raw.npz $work/final.npz $work/rebuilt.json.xz
python3 -SB zeros.py $work/rebuilt.json.xz
~~~

[polar.py](polar.py) records a discarded approach based on fixing the product of half-angle cosines. The resulting convex outer bound on the elementary symmetric polynomials was too coarse. The numerical search and earlier smaller-family tests live [one directory up](../).
