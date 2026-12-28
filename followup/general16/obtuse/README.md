# An unrestricted bound using the projected common neighbors

Both local checks and both radial comparisons give the following bounds for packings in dimension sixteen. The [four-point result](../diamond/verification.md) uses the same long-edge improvement with an additional correction and is slightly stronger.

| Quantity | Certified bound |
| --- | --- |
| Occupied upper density, base certificate | $4632968961156734847554143187/206435250000000297016993991025 < 0.022442722166669$ |
| Occupied upper density, radial replacement | $4633048840431703820990419937/206439550842452764795336806750 < 0.022442641545794$ |
| Simultaneous disjoint allocation per center within radius $\sqrt3$ | $>10.4858628179401$ |

**Proof.** Use the [unrestricted criterion](../../solo16/universal/criterion.md) with the [new alternatives](criterion.md) and $e=.01$, $T=1.61$ at minimum distance one. For the second and third conclusions apply the [radial comparison](../radial/README.md) using [z.json](z.json) and [finite.json](finite.json) respectively. The third line uses [the finite allocation argument](../volume/volume.pdf) after restoring minimum distance two.

[Certificate](claim.json) · [First full check](verify.log) · [Fixed-point check](crosscheck.log) · [First radial check](check.log) · [Second radial check](cross.log). The SHA-256 digest of the local certificate is `4bf9a793986a3e928323c42ede6306cfb4dc4a0efb9e2646c99ec887f5c32796`. The second local verification subdivided 2,412,768 and 29,784,982 nodes.

Replay from this directory using the [earlier installation](../../solo16/universal/README.md).

~~~sh
(
  cd ../../solo16/universal
  python -B weights.py
  python -B verify.py --jobs 3 ../../general16/obtuse/claim.json
  python -B crosscheck.py ../../general16/obtuse/claim.json
)
python -B ../radial/check.py .
python -B ../radial/cross.py .
~~~

[Discovery fit](fit.npz) · [Search history](fit.log) · [Radial fit log](search.log) · [Final solve and certificate comparison](repeat.log). The optional numerical replay uses the earlier software, applying [slopes.patch](slopes.patch) in a temporary directory. Re-solving on the stored grid produced byte-identical exported data here. This can depend on numerical libraries. The [earlier patch](rank.patch) used just the dimension correction in the numerical fit.

~~~sh
bash repeat.sh
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 TARGET=. python -B ../radial/search.py
python -B ../radial/round_bounds.py .
~~~
