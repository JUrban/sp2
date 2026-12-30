# Two free coordinates in dimension sixteen

[Six-page proof](plane.pdf) · [LaTeX source](plane.tex) · [Initial plan and alternate argument with common axes](plan.md)

Use minimum separation $\sqrt8$ here. At every occupied location in a common plane, suppose the horizontal fiber in the orthogonal 14-space is a union of eight full copies of $2D_{14}$. **Every copy can have its own orientation and offset.** There is no constraint on the projected locations except that the resulting sites must be a packing.

* The sharp planar number density is one. Periodic equality forces a unit square grid. The sharp space density is $\pi^8/(16\cdot8!)$.
* For every full bundle $A$ the squared covering radius is at most seven. A single target at squared distance at least $7-a$ for $0\le a\le1/4$ lies within $a$ of a point with seven odd and seven even coordinates in every frame of the bundle. This is a true deep hole. All sites of a second full bundle in that neighborhood can be returned to the deep holes by **one common translation** of length at most $a$.
* On a short triangle the other two bundles are therefore close to a common parity grid. Distances between their corrected sites have even squares. The nearest six-shell or a still closer pair controls the third side. The [Delaunay summation](../../../../geometry/planar-extension.md) uses the reference triangle idea from the [planar density conjecture paper](https://huggingface.co/datasets/PureOne/Cohn-Rajagopal-Density-Conjecture/blob/main/paper/main.tex). The proof includes all needed estimates.

The [one-coordinate result](../line/README.md) handles an arbitrary number of occurrences at each location. This two-coordinate result needs a maximal bundle at every occupied location. It gives no bound of this strength for individual arbitrary checkerboards over a plane or for general packings.

All arguments are analytic. The supplementary integer checks cover the compatible coordinates, signs, bounds involving square roots, Heron identities and example projections.

```sh
python check.py | diff -u check.log -
```
