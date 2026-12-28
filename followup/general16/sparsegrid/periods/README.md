# Intermediate period cells in dimension 16

[Eight-page paper](periods.pdf) · [TeX](periods.tex) · [Original plan](plan.md) · [Smaller cell](../README.md) · [Largest cell](../four/README.md)

Let $L$ be Barnes–Wall of minimum length two, $G=L^*$, and let $4G\subseteq H\subseteq 2L$ be periods of a packing drawn from the sites of $G$. No assumption of linearity of the occupied classes is made.

For **133,523 of the 417,199 choices** of $H$, the sharp number density is $1/16$, and equality implies the smaller periods $2L$ and all squared distances even. With $d$ sites missing from the maximum we can change at most $644d$ sites to obtain those periods while preserving separation. The [paper](periods.pdf) also handles small perturbations.

For the other 283,676 choices, **the two-point Fourier linear program cannot give the target**. The packing question there remains unresolved. The condition in the paper only uses the index $[2L:H]$ and one count in the binary quadratic space $L/2G$.

| Index | Sharp choices proved | Other choices |
|---|---:|---:|
| 1 | 1 | 0 |
| 2 | 255 | 0 |
| 4 | 10,795 | 0 |
| 8 | 95,130 | 2,025 |
| 16 | 27,342 | 173,445 |
| 32 | 0 | 97,155 |
| 64 | 0 | 10,795 |
| 128 | 0 | 255 |
| 256 | 0 | 1 |

## Full verification

Use Python 3.10 or later, NumPy, SymPy and about 6 GB of free RAM. Run from this directory. The programs read [the neighboring file](../four/check.py) for the lattice basis and shell construction.

~~~sh
python -B space.py
python -B lift.py
python -B check.py
~~~

* [Subspace enumeration](space.py) · [log](space.log). Enumerate orbits using five isometries and determine all immediate inclusions. The final test repeats this step.
* [Extra frequencies](lift.py) · [log](lift.log). The signed function from the first proof, with its odd term distributed over the enlarged period cell, has transform bounded below by $-7/4$ on these frequencies.
* [Direct checks](check.py) · [log](check.log) · [integer data](data/). The program checks the original signs and every Fourier coefficient for nine functions on six groups. It uses no numerical tolerances or assumptions on orbit sizes. Pass file stems as arguments for a shorter check, for example `python -B check.py 3a 3a-dual`.

## How the tests were found

The numerical search split the groups into orbits by first taking orbits on the low binary digits. Over a representative of each low orbit, words in its stabilizer act by affine binary maps on the high digits. This gave manageable linear programs. At first a few orbit counts from sampled generators were inconsistent between the two sides. Increasing the number of generators and checking transform orthogonality helped locate accurate support lists.

For the three sharp files, the second search maximized the least Fourier coefficient outside the old frequencies while keeping the sharp objective. For each of the three obstruction pairs, the search instead maximized the original objective and kept its dual as well. In every case the proposed support and lists of zero constraints left a one-dimensional rational nullspace. Clearing denominators gave the integers in the files. A few lists of four matrices were too short to generate all entries from the given representatives. The size checks detected this and longer lists are used where needed. Neither the search nor group generation claims are required to verify the result.
## Beyond the scalar bound

For type 3a, [distinguishing the sites with partners](../partners/README.md) improves the bound from 529,047 to 526,196. This uses a two-by-two matrix at each frequency. The sharp answer remains open.
