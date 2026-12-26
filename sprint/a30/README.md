# Independent referee audit of unrestricted packing bounds

I found no gap in the density inequalities for the 270 witnesses identified in [the audit log](audit.log). They cover dimensions 9–48 except 24 in [a09](../a09/README.md), followed by every dimension 49–279 in [a18](../a18/README.md). Each entry checks a strict decimal endpoint for occupied volume fraction and a strict decrease from the corresponding earlier workspace endpoint. These are upper-bound comparisons. They do not establish priority or determine the exact densities.

* [Euclidean argument and verifier review](EUCLIDEAN.md) covers the two-shell fits, contact terms, periodic approximation, pure radial rows and the special power profile.
* [Independent spherical argument](SPHERICAL.md) covers all 88 spherical code inputs, with a separate exact implementation and [its log](caps.log). I also replayed the pinned C11 checker. All 39 ordered lists of squared cutoffs and integer bounds agree.
* **9D uses a published calculation.** I checked the definition, cutoff, bound and applicability of the 373 average degree estimate against [de Laat, de Oliveira Filho and Vallentin, §6, Table 2](https://arxiv.org/pdf/1206.2608#page=29). I did not recompute their semidefinite program. Dimensions 10 and 11 use no counts.
* **51D passed two separate geometric proofs.** The [first-derivative proof](power.py) covers 490,841 boxes without reading a trace. I also reviewed the original interval and coverage logic and replayed its 53,227 leaves. The [51D log](power51.log) records both results. The independent radial code checks the full-rank blocks, origin charge, radial signs and endpoint again. The initial geometric replay passed before a separate table check encountered a change in the dimension list during the run. I checked the unchanged 51D witness and final table together after the file set stabilized.

One precaution for future inputs is to check the interface between an open count cutoff and a harmonic shell split. Every count cutoff here is strictly below the split, asserted in [audit.py](audit.py). The [interface discussion](EUCLIDEAN.md#radial-signs-and-interface-checks) gives a convention if both jumps coincide in a later witness.

## Reproduction

The audit uses the repository root as the working directory. I used the clean SpherePackings checkout at `2c4de7105a1fe291f46628212d1147f56e9aba82`, Python 3.12.3 with assertions, python-flint 0.9.0, FLINT 3.6.0 and GCC/G++ 13.3 on little-endian x86-64. The original 51D geometry check also uses SymPy. The independent scripts import no original solver or verification routine. The 51D cyclic verification is a separate command. All proofs rely on ordinary mathematical and software inputs, including the addition theorem, Poisson summation, and correctness of the arithmetic libraries.

From the project root, run the following for the independent checks and the pinned 51D geometry.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
taskset -c 17 venv/bin/python sprint/a30/caps.py > sprint/a30/spherical.tmp
diff -u sprint/a30/caps.log sprint/a30/spherical.tmp
taskset -c 17 venv/bin/python sprint/a30/audit.py > sprint/a30/density.tmp
diff -u sprint/a30/audit.log sprint/a30/density.tmp
taskset -c 17 venv/bin/python sprint/a30/power.py
taskset -c 17 venv/bin/python sprint/a30/tables.py
taskset -c 17 venv/bin/python sprint/a18/check.py --geometry 51
~~~

`caps.py` and `audit.py` also accept positional dimensions. The two final fields of each audit row are the SHA-256 digest of the witness bytes and the digest of the geometry input serialized as sorted-key JSON. A dash means no kernel is needed. The last field of the independent 51D power-profile result must agree with the 51D geometry digest in the audit log. The log shows the numbers of accepted finite pieces in the Fourier and physical ray proofs, compact pair pieces and triangle boxes. A separate positive translated tail completes each ray. The counts and choices of subdivision may depend on the arithmetic implementation. To compare witness identities and endpoint labels, run `taskset -c 17 venv/bin/python sprint/a30/audit.py --match`.

The following commands exercise the original proof path without regenerating the authors' tables. For the split 9–48D replay, compare the count-list digests for every dimension. The independent audit also checks these digests against [caps.log](caps.log).

~~~sh
taskset -c 17 venv/bin/python sprint/a09/counts.py
taskset -c 17 venv/bin/python sprint/a09/replay.py --separate-counts
taskset -c 17 venv/bin/python sprint/a18/check.py --geometry --geometry-through 96 --reuse-51
~~~

These commands repeat the original batched checks through 96D and the radial checks through 279D. Above 96D, the independent checker re-evaluates all compact angular data. Removing `--geometry-through 96` also exercises the original angular implementation above 96D.

The comparisons use [bounds/results.csv](../../bounds/results.csv) and [the high-dimensional baseline](../a18/baseline.csv) from project commit `cfdc8e539cc6a3b9ef5ca465cf3c432df2e1bddc`. The audited tables correspond to commits `cd0120d` for a09 and `d53b7fb` for a18. The logged identities define the scope of this audit if newer witnesses are subsequently installed.
