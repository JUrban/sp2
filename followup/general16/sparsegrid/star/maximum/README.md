# Optimal 256-line systems and the maximum outer shell

**[Application to 120 odd classes and distant tests](../../../distant/steps/README.md).** Use the antipodal and difference-lattice conclusions to propagate periods from a full shell of 512 senders.

[Paper](maximum.pdf) · [TeX](maximum.tex) · [Sharp bound on the shell](../README.md)

There are two starting hypotheses.

1. For 256 lines in real dimension 16 with absolute cosines at most $1/3$, take both directions at length $\sqrt3$. **No lattice or computer verification is needed as an assumption.** The bound and examples are known, see [Ganzhinov and Szöllősi, Example 2.22](https://doi.org/10.1007/s00454-021-00276-6). The converse in Sections 3–5 uses the moments of a design to force integer squared norms in the dual of the difference lattice. Poisson summation then gives an even unimodular extension. The [rank-sixteen classification](https://arxiv.org/abs/2105.07868) gives two coset problems.
2. Within the reciprocal Barnes–Wall grid of minimum $\sqrt2$, select 512 points at radius $\sqrt3$ with separation two. Here even antipodality needs proof. Section 2 uses an integer certificate to force it. The first result now applies.

Both hypotheses give exactly the same configurations up to isometry. Use two groups of eight coordinates. On each independently, partition all odd binary words into eight codes of minimum Hamming distance four. Label each code by a different axis in the opposite group. For every word take the half-sign vector on its group and add a unit vector on the indicated axis, using both signs. The description allows repetitions up to isometry.

**Every such set is the entire nearest shell of a hole of radius $\sqrt3$ in some periodic packing of number density $1/16$.** Only one isometry type fits in any translate of a packing lattice of minimum length two. For this test use the covolume of the integral span of differences, which takes all four values $2,4,8,16$. The single lattice type has covolume 16 and its differences generate Barnes–Wall. No unrestricted lattice optimality result is required.

Section 5 also proves $16m+n\le512$ for mixed inner and outer populations when their squared distances are all even. Equality gives a first moment identity with weights 12 and 1.

## Replaying the antipodality proof

Run here, using the [tree choices](../trees.txt) from the earlier bound.

~~~sh
g++ -std=c++20 -O3 -fsanitize=undefined -fno-sanitize-recover=all check.cc -lgmpxx -lgmp -o /tmp/max16
/tmp/max16 ../trees.txt < certificate.txt
python -B cross.py
~~~

Both the [permutation check](check.log) and [coordinate check](cross.log) give the final negative integer $-1868472841040778224142918$ from the [witness](certificate.txt). The second uses NumPy, SciPy and python-flint. They were implemented within the same project. External review of the proofs and priority is still needed.
