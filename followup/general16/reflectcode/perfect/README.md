# Fixed-code minima need not be integral

[Four-page paper](perfect.pdf) · [LaTeX](perfect.tex) · [Independent integer check](check.py) · [Log](check.log) · [Contact moments](../../stretch/README.md) · [Lattice theorem](../../../solo16/single/README.md)

A reader suggested applying perfection and rounding to a fixed binary code. **Perfection and strict eutaxy do hold** at every minimizing metric. The explicit even five-, six- and nine-site examples pass both tests, by the positive contact weights and exact full-rank moment operators in the stretch paper. They are strict local minima.

**The proposed universal integrality conclusion fails.** The paper exhibits two codes with trivial translation stabilizer that span the entire quotient and have minimum ambient covolume exactly $1/2$. Every minimizing metric for these codes is nonintegral. Their displayed metric is the one on $\mathbb Z^{16}+\mathbb Z(1/2,\ldots,1/2)$. The contacts between the two sectors alone generate the whole ambient lattice.

| Binary rank | Sites | Optimal volume per site | Density relative to Barnes–Wall |
|---:|---:|---:|---:|
| 10 | 22 | $512/22$ | $22/32$ |
| 16 | 2013 | $32768/2013$ | $2013/2048$ |

Each difference set contains a large packing subspace. This and the lattice theorem give the exact lower bounds on volume, conditional on that earlier research proof. The nonintegrality obstruction is independent of it. An integral ambient lattice would have positive integer Gram determinant, while our construction gives determinant $1/4$. The same obstruction applies to every affine basis in binary ranks ten through sixteen. The small-rank cases are open.

Run `python -ISB check.py` here to check the ranks, differences, stabilizers and counts. Only standard Python is needed.
