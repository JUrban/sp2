# A four-fifths criterion for quarter squared distances

[Seven-page proof](anchor80.pdf) · [LaTeX](anchor80.tex) · [One-point theorem](../README.md) · [Initial plan](plan.md)

Let all squared distances among sites of a set in dimension sixteen belong to $\frac14\mathbb Z$. Suppose some subset of separation at least two with even squared distances has upper number density at least **$1/20$**, four fifths of the Barnes–Wall number density. Require each remaining site to have one weak sign of $\sin(\pi d/2)$ against this subset, with $d$ the squared distance. The sign can vary from site to site.

**All squared distances in the entire set are then half-integers or integers.** In fact the set is on a translated half of one even integral lattice. For unit balls and the same sign on every pair, the [half-integral theorem](../../../half/cover/README.md) now gives the sharp bound.

The criterion assumes no specific grid or periods. The quarter assumption and the large even part remain. Existence of the part even under a hypothetical violation of the sharp bound is open. The density threshold concerns absolute density, so a subset comprising 80% of a packing denser than Barnes–Wall would suffice.

## Review and checks

* Sections 2–3 choose a maximal even overlattice using all site differences multiplied by eight. The [one-point theorem](../onepoint.pdf) handles the unimodular case. The root count in Section 3 uses the [modular pair](../../../../../solo16/modular.pdf), or the same argument as [the earlier single-residue proof](../../../odd/integer/integer.pdf).
* The first [enumeration](filter.py) generates multisets of root components subject to the capacity bound. After binary rank and dual norm tests fifteen remain. The second [calculation](audit.py) starts from rank partitions and separately enumerates the dual cosets. It also checks the fourteen exclusions by projection. For the last case Section 6 uses tight occupancy on lines in a root direction.
* The calculations are drafts for mathematical review. No formal verification is claimed.

Run both standard-library checks from this directory. The last three commands repeat the new one-point checks with NumPy needed only for the last.

~~~sh
set -eo pipefail
python -ISB filter.py | diff -u filter.log -
python -ISB audit.py | diff -u audit.log -
cd ..
python -ISB verify8.py | diff -u verify8.log -
python -ISB verify16.py | diff -u verify16.log -
python -B audit.py | diff -u audit.log -
~~~
