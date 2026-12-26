# Finite packing witnesses with three ambient rows

These are upper bounds for the occupied volume fraction of arbitrary equal-ball packings. They use the [finite graph inequality](../lead/paths/README.md) with stabilizer weight $(k,m)$ and a family of ambient weights $(i,j,h)$. The case $m=0$ recovers a two-row comparison. We condition on the representation-theoretic inputs of *Ten Advances*, Ch. 2, especially (74), (76), (78) and (113). See also the [Casimir calculation](../a34/casimir.md). The [extension to any row count](longer.md) gives a pair-counting proof of dimension convexity. The exact [small checks](longer.py) of these formulas go through six ambient rows.

## Results and sources

The [merged CSV](results.csv) gives **62,537 strict upper bounds**, one in every dimension 3000 through 65536. The stabilizer has one row through 13999 and two rows from 14000 through 65536. Every printed endpoint improves the corresponding [two-row block table](../lead/paths/results.csv) at commit `de9e87b` by a factor exceeding **1.76**. The smallest factor is about 1.76559 at dimension 3157. The largest is about 555.69 at dimension 65536. This comparison is specific to those choices and methods. It makes no claim to a sharp density or a comparison with every other finite bound. In particular there are also [multiplier searches](../a36/README.md).

The [three-row block table by itself](blocks.jsonl) beats the two-row block table in all 51,537 dimensions from 14000 to 65536. The [comparison log](compare.log) reports both that comparison and the representative singleton bounds. We further control logarithmic radial averaging by sparse graph moments, including a lower bound for the squared matrix coefficient at the chosen angle. That method works with either number of rows.

| Field `source` | Proof | Certificate | Entries selected |
|---|---|---|---:|
| `blocks` | [Three-row interpolation](blocks.md) with the uniform radial factor | [blocks.jsonl](blocks.jsonl) | 44,531 |
| `radial_blocks` | [Interpolation of the angular and radial tests](radial_blocks.md) | [radial_blocks.jsonl](radial_blocks.jsonl) | 17,989 |
| `radial` | [Sparse Casimir tests](radial.md) | [radial.json](radial.json) | 17 |

For selected dimensions the radial test has direct comparisons with the same argument applied to a two-row trial. Numbers below are strict upper endpoints and use decimal scientific notation.

| Dimension | Two-row trial | Three-row trial |
|---:|---:|---:|
| 16384 | 1.531772411E-2951 | 1.348803812E-2951 |
| 32768 | 1.481449971E-5923 | 2.893306331E-5924 |
| 49152 | 6.119411067E-8898 | 1.919071122E-8899 |
| 65536 | 1.879559153E-11873 | 8.373767337E-11876 |

## Replay

Run from the root of this repository and keep assertions enabled. The default verification uses Python and python-flint. It reads all [integer vectors](vectors/) directly, including those for the Casimir tests. Each compressed JSON file contains the three integer parameters, an integer proposal for the radial test where applicable, and one or three sparse maps. Each map is stored in runs with consecutive first indices. Three successive cumulative sums decode the coefficients within a run. See [vectors.py](vectors.py) for the short reader.

```sh
venv/bin/python -B sprint/a35/replay.py
```

To repeat the exploratory solver as part of the proof check, use the optional commands below. We used Python 3.12.3, NumPy 2.5.5, SciPy 1.18.1, python-flint 0.9.0 and g++ 13.3.0 on x86-64. The numerically proposed integers may change with the environment.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
taskset -c 8 g++ -O3 -march=native -ffast-math -shared -fPIC sprint/a35/relax.cpp -o sprint/a35/relax.so
taskset -c 8 venv/bin/python sprint/a35/replay.py --regenerate
```

The [replay](replay.py) checks the witnesses and the merged CSV. Append `--dimension 65536` to check only the printed bound for that dimension, or replace 65536 by any integer from 3000 through 65536. Use `--only` followed by a source name for one family. Additional choices are `audit` for the [small formula checks](audit.py), and `witnesses` for four [unweighted trials](witnesses.json) that motivated the later work. Use `--assemble` for a quick reconstruction from saved intervals and singleton values, skipping verification of the certificates. The [assembly log](assembly.log) shows the comparison and counts. Use `--write` to rewrite the merged CSV.

We rechecked the block certificates in sections with the same endpoint verification routines used by [section.py](section.py). We [matched every final record](recheck.log) to the exact rechecked lines, covering 170 three-row blocks from 14000 through 65536 and 429 radial blocks from 3000 through 21000. The [singleton replays](radial.log) and [unweighted checks](witnesses.log) ran separately. We then verified the final scalar interpolation conditions and reconstructed all entries with `--assemble`. The unqualified replay command above runs the checks together.

The C++ helper, NumPy and SciPy **propose** integer weights. No floating-point estimates, eigensolver claims or optimality assumptions enter the proofs. For the unweighted case the [directed check](check.py) uses the parameters $n,k,m$ and a nonnegative integer map $v$. The radial tests add two signed integer maps, with separate bounds on rounding errors. All certified checks use integer arithmetic and Python-FLINT Arb. The certificate files store the numerical recipe and directed enclosures. If floating-point implementations differ, the verifier accepts a regenerated trial only if it meets the recorded inequalities. The singletons in `radial.py` and `check.py` can also be replayed by appending a dimension to the script command.

## Formulas for the check

Take $n\ge8$ and $i\ge k\ge j\ge m\ge h\ge0$, all integers. Use the doubled shifted lengths
$$
 X=(2i+n-2,2j+n-4,2h+n-6),\quad
 Y=(2k+n-3,2m+n-5),\quad R=n-6.
$$
For an undirected unit edge increasing one row, write $x$ for its component of $X$ at the lower end and $y,z$ for the other components. Multiplying forward and backward probabilities from (76) gives the square of the symmetric weight
$$
 J_e^2=\frac{(x+R)(x+2-R)\prod_{t\in Y}((x+1)^2-t^2)^2}
 {4x(x+2)\prod_{t\in\{y,z\}}(x^2-t^2)((x+2)^2-t^2)}.
$$
The denominator is positive on valid edges. We discard any edges leaving the finite support.

For row lengths $u_1,\ldots,u_l$ in $SO(N)$ with a zero tail, the dimension is
$$
 \prod_{a=1}^l H_{N-2a+2}(u_a)
 \prod_{1\le a<b\le l}
 \frac{(u_a-u_b+b-a)(u_a+u_b+N-a-b)}
      {(u_a+b-a)(u_a+N-a-b)},\qquad
 H_N(t)=\binom{N+t-3}{t}\frac{2t+N-2}{N-2}.
$$
Indeed, the factors of Weyl's formula (113) containing a given earlier row $a$, with all later rows set to zero, give its one-row dimension in dimension $N-2a+2$. Each nonzero later row changes its pair factor by the displayed ratio. This works in both parities. Use $N=n$ for $D_{ijh}$ and $N=n-1$ for $d=\dim E_{km}$.

Given any nonzero vector of nonnegative integers $v$, form
$$
 \lambda=\frac{2\sum_e\lfloor 2^{72} J_e\rfloor v_{e_1}v_{e_2}}{2^{72}\|v\|^2},
 \quad s=\frac{(n+2)\lambda-2}{n}.
$$
The floor uses an integer square root of the floored scaled square. Require $0<s<1$. Then $v^T(J-sI)v\ge (\lambda-s)\|v\|^2>0$. By the simplex maximization argument in the linked graph inequality one need only check the quadratic form, even when $(J-sI)v$ has negative entries. As $(1-s)/(\lambda-s)=(n+2)/2$, annular projection yields
$$
 \Delta_n\le
 \frac{(n+2)(\sum_{ijh}\sqrt{D_{ijh}}v_{ijh})^2}{2d\|v\|^2}
 \frac{((1-s)/2)^{n/2}}{1-\max(0,2s-1)^n}.
$$

## Numerical proposal

For each $(j,h)$ the largest retained $i$ is selected approximately by a common ceiling on $\log D$. This permits sloping boundaries in the three coordinates. Near that ceiling the first coordinate starts with an Airy profile, the other two with Gaussian profiles. The search uses damped, extrapolated tridiagonal solves along the first coordinate to target $Jv-sv=g b$ on the active set with $b$ proportional to $\sqrt D$. Each step truncates negative weights and renormalizes. This exploits much larger edge weights in the first direction than in the other two. For the unweighted angle estimate we retain the best trial and round after scaling its maximum to $2^{45}$. For the radial proof we use a higher integer scale of $2^{59}$ and can keep the final iterate to reduce componentwise residuals.

In `args` the entries are $n,k,m,L,J,H$, the half-width around $J$, depth in $i$, maximum $h$, iterations, $g$, and momentum. Here $L,J,H$ are reference row lengths for the common ceiling. A negative iteration field selects the last iterate after that many steps in absolute value. The [asymptotic probe](asymptote.py) and [coarse search](scan.py) are heuristics. The certified comparisons concern the explicit endpoints in the file. They do not prove an improvement over all two-row choices.
