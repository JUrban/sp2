# A positive pair measure excluded by a fourth moment test

[Five-page paper](twosides.pdf) · [LaTeX](twosides.tex) · [Exact data](atoms.txt) · [Search and correction procedure](search/README.md) · [Plan](plan.md)

At number density **0.09484** the pair relaxation admits the bands in the [fourth moment theorem](../wave.pdf). That theorem excludes the bands for periodic packings starting at **0.0945**, regardless of higher frequencies. The example uses positive tempered measures which are exact Fourier transforms of one another, with the hard core and atom at zero in physical space. Thus all the Schwartz pair identities hold. Both exterior continuous densities are strictly positive. These measures are artificial. They do not give a packing.

The artificial offset measure also has contact mass **6800**, below the [6999 bound](../../../angular/record/README.md). Its three short-range integrals lie in $(7009,7010)$, $(7018,7019)$ and $(7031,7032)$, passing the [three weighted kissing allowances](../../../mean280/taper/total/README.md) used for the [general upper bound](../../../tapered/README.md). The comparison is with these scalar tests. The fourth moment uses phase information that the pair relaxation does not impose.

## Verification

Run the following in this directory with Python and python-flint (tested with 0.9.0) and assertions enabled. Both verification programs use Arb interval arithmetic and exact integer subdivision. One uses orthogonal polynomials and the other monomials with a uniform norm. The discovery code is independent of verification.

```sh
set -eo pipefail
python -B check.py  | diff -u check.log -
python -B counts.py | diff -u counts.log -
python -B audit.py  | diff -u audit.log -
```

The [first version](plan.md) of the idea focused on solving the equations for two gaps. The original weights in 74078bbd gave a contact mass over 7006. Imposing 6800 and correcting the other weights to match the low Jacobi projections resolves that issue. All three checks apply to the current data. This computer-assisted proof draft awaits outside review.
## Stronger local counts

The exact pair still passes all three [cubic tests](../../../power/quadratic/README.md), at about 7024.00, 7031.50 and 7043.10 respectively. See the [check](cubic.py) and [output](cubic.log). In terms of the old linear weight $w$ the new integrand is $(90w-26w^2-w^3)/63$. Run

~~~sh
python -B cubic.py | diff -u cubic.log -
~~~
## Benchmarks for wider weights

[All counts](power.log) · [Code](power.py). For the mass at squared lengths $4+x$ sum $(1-x/h)_+^p$. Most relevant to the [new angular test](../../../power/combined.md) are the following results at $p=4$, each to within .01.

| $h$ | $1.2$ | $1.4$ | $1.5$ | $1.6$ | $1.8$ | $2$ |
|---:|---:|---:|---:|---:|---:|---:|
| Mass | 7134.47 | 7174.28 | 7193.95 | 7213.40 | 7251.66 | 7289.31 |

The row $p=0$ in the log counts all $x<h$. There is mass between 7131 and 7132 through .4 but over 7634 through .6. These numbers concern the first spectral model. The [replacement](../../physical/onepair.pdf) keeps the discrete physical masses, while the continuous density can change. Run the following in this directory.

~~~sh
python -B power.py | diff -u power.log -
~~~
