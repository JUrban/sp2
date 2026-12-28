# Eight missing contacts

[Twelve-page paper](contacts.pdf) · [LaTeX](contacts.tex) · [Research plan](plan.md) · [Earlier volume assignment](../together/README.md)

A model is a rotated and translated Barnes–Wall lattice with a chosen center among its sites. Its contacts at that center are the 4320 sites at distance two. Every statement below concerns packings of unit balls.

* **Theorem 4, pp. 3–5.** At least eight of the 4320 contacts must be deleted before a new contact can be inserted. At equality it is a dual vector of squared length four outside the lattice and the eight deletions determine it. This holds for arbitrary real displacements. The proof uses degree-six moments, a partition of the fifteen points of binary projective three-space and sign constraints.
* **Theorem 1, pp. 6–9.** Whenever two touching sites each have at least 4312 of their own model contacts present, their models agree. Extra contacts are allowed. A separate version on page 7 allows 55 omissions at each site when all contacts belong to the models.
* **Theorem 2, pp. 9–12.** Suppose some nonempty subset of sites has at least 4312 model contacts **within the subset** at each of its sites. Then the entire packing satisfies the sharp Barnes–Wall bound. Periodic equality forces Barnes–Wall. For any finite collection of $m$ sites outside the resulting common lattice, at least $30m$ distinct lattice sites within distance $\sqrt2$ of the collection are vacant. Section 7 attains this ratio in the limit with a periodic array of replacements.

The hypothesis is local to the specified subset. There is no assumption on distance spectra, the other sites, periodicity, or prior agreement between the orientations. We have no proof that an arbitrary denser packing must have any such subset. Even a small generic deformation can lose all these exact contacts.

## Checks

Keep the parent folder and run with standard Python 3.10 or later and assertions enabled.

~~~sh
python -B check.py
python -B audit.py
python -B cost.py
~~~

[check.py](check.py) and [its log](check.log) cover the contact products, the [minor](shared.json), the spherical moment values, all 56 partitions into lines and the line parity weights. [audit.py](audit.py) and [its log](audit.log) give a separate enumeration in the other coordinate system. They check the minor directly from the paper using integer elimination and test all 3015 possible second replacements sharing a vacancy after fixing the first one. [cost.py](cost.py) and [its log](cost.log) enumerate the affected sites modulo the proposed periods. With two short periods, 92,772 retained sites lose contacts, none more than eight. With a third short period one loses twelve.

The counting and geometric arguments are written out in the paper. These numerical checks are supplementary. For review, pay particular attention to the equality conditions for seven bad lines, the two distinct extension arguments for the 280 and 252 common neighbors, and the step forcing *all* sites at distance two from a replacement to belong to the subset.
