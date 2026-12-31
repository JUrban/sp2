# The single odd residue theorem in dimension sixteen

[Seven-page draft](integer.pdf) · [TeX](integer.tex) · [Initial derivation](plan.md) · [Notebook](../../../NOTEBOOK.md)

Pack unit balls with **integer squared distances**. Suppose all the odd ones are equal modulo four. Thus either of the following lists is allowed.

* $4,6,7,8,10,11,12,14,15,16,\dots$
* $4,5,6,8,9,10,12,13,14,16,\dots$

The sharp upper density is $\pi^8/(16\cdot8!)$. No period, lattice, binary rank, determinant, or bound on the number of sites is assumed. The first list is the integer part of the [complementary bands](../../README.md). Arbitrary real distances and the use of both odd residues remain open.

## A quantitative statement

In counting centers, give weight $1+1/1023$ to any center with even one odd squared separation from another center, anywhere in the packing. Give weight one to all other centers. The upper uniform weighted number density is at most $1/16$. If the ordinary number density exceeds $1023/1024$ times the target, the same statement holds with weight $4/3$. The count and added weight use the **same balls** for taking the limit.

Periodic equality forces every squared separation to be even, so the [periodic classification](../../../../solo16/modular.pdf) applies. Page 7 gives two nonperiodic examples with the same density, each having exactly one odd pair.

## How to read the argument

1. **All determinants outside powers of four.** Pages 1–5 give this argument. On an even lattice of covolume $V$ the fraction of points occupied is at most $1/\lceil16/V\rceil$. Use a root component to get the integer denominator. The root count can be obtained from either [the modular pair](../../../../solo16/modular.pdf) or an independent [degree-57 Gaussian estimate](../../../../solo16/even.md). The [standard root counts](https://arxiv.org/pdf/2105.07868#page=6) enter in both cases.
2. **Apply the rounded bound more than once.** The binary labels keep a squared-norm bit and all pairings modulo one. Within a class, compare lifts and their affine spans. The two products in this argument are twice the inner product on the whole lattice and the ordinary inner product on its even radical. Use the rounded occupancy bound on a greedy independent set, then on its subsets avoiding one or two selected columns. Thirteen rows of arithmetic suffice at every determinant.
3. **Powers of four.** These give a grid embedding. The earlier lemmas on [counting outside sites](../layers/outside.pdf), [slicing the vacancies](../layers/slice/slice.pdf) and [extracting a rootless lattice](../layers/slice/grids.pdf) apply. Page 6 tracks their slack. Near the target all sites have even norm in the dual of an even rootless lattice of covolume sixteen after translating a center to zero. A center involved in an odd pair forces 32 missing opposite sites at vacancies of that lattice.

## Verification

Run the following checks here with Python 3 and assertions enabled.

~~~sh
python -ISB table.py | diff -u table.log -
python -ISB crosscheck.py | diff -u crosscheck.log -
(cd ../../../../solo16 && python -ISB even_check.py | diff -u even.log -)
~~~

The [first check](table.py) computes 1,170 exact bounds in the paper. The [second](crosscheck.py) retains the original determinant through 1026 and enumerates possible affine dimensions, with a different subdivision. This gives 6,571 parameter cases with 4,515 additional comparisons where the preliminary estimates are insufficient. It also checks the margins on the grids and the two examples. The grid arguments have [their own checks](../layers/slice/README.md).

These are research proofs awaiting independent review. The computations check the arithmetic. In particular they cannot establish that the lifting, root counts, grouping inequalities or limiting arguments have been applied correctly. The assertions concern this distance condition and leave the unrestricted problem open.
