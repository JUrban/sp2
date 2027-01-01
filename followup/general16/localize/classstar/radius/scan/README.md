# Calibrated contact windows on the reciprocal Barnes–Wall grid

[Paper](windows.pdf) · [LaTeX](windows.tex) · [Ten exact completions](cover.log) · [Joint multiplicities](joint.log) · [Exact pair obstruction](verify.log)

**Exact transition.** [The two-frame theorem](frames/README.md) proves all ten unrestricted contact maxima by hand and extends them to every mixed choice. For rows alone the same formula holds through fifteen. At sixteen the complementary masks exceed it by sixteen contacts.

**Superseding result.** [The elementary counterexample](split/README.md) rules out this entire line on the full grid, and even gives a uniform gap for arbitrary angular weights. The three-phase and ten-completion theorems below retain their stated hypotheses.

At a probe count sites by squared distance. Write the calibrated score as

$$ W_s=4320(1-s)m_0+(135-120s)m_2+\frac{135}{16}m_3+s m_4. $$

The goal is $W_s\le4320$. The grid packing problem remains open. The bound would give sharp packing density on the full reciprocal grid by summing over probes. It would still leave arbitrary packings to consider.

## What holds for point sets

* **Sections 1–3.** Even an angular test through four reduces to this line. At a vacant probe confine the sites to two root phases and their sum of odd norm. The bound holds precisely from $s=3/8$ onwards in the nonnegative family. There is an exact contact formula in terms of rows and columns. A configuration with 17 roots, 256 points on the next shell and 1680 contacts forces the threshold in the unrestricted problem too.
* **Section 4.** For the ten specified overloaded stars the largest possible numbers of contacts, now from arbitrary phases, are 210, 301, 364, 393, 429, 468, 486, 496, 510 and 528. Pairing cliques closes the last three cases. Arbitrary deletions from the specified third shell still permit a proof at $s=5/16$. Adding a fifth shell to a radial test still requires $s\ge315/848$.
* **Section 5.** At any omitted site of squared norm three the number of conflicting contacts, weighted eight at squared separation two and one at three, is at most 227. This yields a criterion on any number of phases on page 8. The certifying integer Gram factor has only 222 entries before transport.

## What the relaxation permits

The [floating scan](scan.log) suggested a lowest sampled score around 5839 near $s=0.65$. Many solver statuses warn about accuracy. **Theorem 5** is independent of the scan. One exact assignment of single and pair weights scores $343/256$ of the target for every $s$, with integer total counts 19, 382 and 2280 through second moments. It obeys the positive semidefinite constraints and the extra tests on pages 9–10. One representation of its local joint moments has about 3766 overloaded positions, against just 72 in the real 528-contact completion. Nothing asserts it can be realized.

## Exact replay

Use Python 3.10 or later with NumPy. The fourth check also uses SciPy for graph traversal and python-flint for integer characteristic polynomials. Run in this folder with assertions enabled. These commands do not call optimization software.

~~~sh
set -eo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for f in cover fivecheck block verify
do
    python3 -B "$f.py" | diff -u "$f.log" -
done
python3 -B cover.py --joint | diff -u joint.log -
~~~

The clique covers use positive rational multipliers. Each compressed row gives numerator, denominator, cost and vertex indices in enumeration order. A cost-one row is a clique. A cost-two row lists two five-cliques with their distinguished endpoints last and one additional vertex. Overlap is permitted and counted twice. The program checks all the edges needed for validity before summing the weights. The exact positivity check for the simultaneous obstruction uses three complementary restrictions of orders 136, 28 and 41 after removing the known null vectors. The PDF builds in two passes of pdflatex.

## Optional searches

[findcover.py](findcover.py) rebuilds the covers in a fresh working directory with NetworkX and SciPy. It refines vertex and clique colors and uses linear programming on the color counts. Other solver versions may find different covers. Full search setup uses the [parent trial script](../trial.sh) and the matrix search tools it references in the Git repository. From the scratch directory prepared by that script, run [capsearch.sh](capsearch.sh) to regenerate a contact factor. For the other searches set PYTHONPATH as in the parent trial script, adding the present directory, and create a subdirectory named scan in the working directory. Run [scan.py](scan.py) to examine the line, or [prices.py](prices.py) followed by [roundpick.py](roundpick.py) to recover a rational assignment from a numerical solution. The latter uses SymPy and SciPy. Copy the generated file from the scratch subdirectory as solution.txt in a separate verification directory before checking it.
