# Arbitrary heights and small sideways motions

[Five-page paper](tubes.pdf) · [LaTeX source](tubes.tex) · [Plan and local identity](../plan.md)

At minimum separation $\sqrt2$, in any dimension $n\ge3$, the upper number density is at most $1/2$ if the sites are all within $1/(32n^2)$ of $\mathbb Z^{n-1}\times\mathbb R$. Heights are arbitrary. A nontrivial finite change to the checkerboard $D_n$ in these cylinders must lose points. Proposition 3 bounds the losses quantitatively.

For unit balls in sixteen dimensions take **32** isometric copies of $\sqrt2\mathbb Z^{15}\times\mathbb R$, with independent orientations and offsets. All points within $\sqrt2/8192$ of the union have the sharp Barnes–Wall density bound if mutually two-separated. Periodic equality gives 32 whole checkerboards with the respective orientations. During a finite change of a packing union of such checkerboards, each inserted site may use any of the arrays on its own. The result uses one fixed set of arrays and an explicit tolerance, with all heights and all occupancy free. The earlier [two-array theorem](../../replace/windows/README.md) has different grid size, different assumptions and a different proof.

The proof sums successive height gaps over adjacent columns. A vector identity at a checkerboard contact star bounds the sum of squared transverse changes by linearized contact openings and the count of missing steps. On the good edges the linear terms cancel except for vertical gap changes and boundary contributions. On the other edges the long gaps pay for the loss.

The proof requires no computation. The supplementary integer checks cover the scalar polynomial and verify the incidences and matrix identity directly in six dimensions including 16.

```sh
python check.py | diff -u check.log -
```
