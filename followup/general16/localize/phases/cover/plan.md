# Selecting where to count

Jan 1, 15:36 UTC. A phase here is one coset of B in G=B*. Keep squared
minimum 4. In the midpoint argument it seemed necessary to eliminate
odd squared distances successively. The files ../lift/seven/ record
why I am setting that aside. Run seven.py then endpoint.py then direct.py
with the lift directory on PYTHONPATH and LV an empty scratch directory.
Even with 120 outer orientations, the last midpoint search leaves 15
triples. See also ../../odd/saturation for a separate short compatibility
test. None of these searches is used as a proof.

Instead, choose a translate z where all but one of the source phases
have even squared distances to the probe. A nonzero even phase supplies
32 inner roots, worth 16 each. The single odd phase h supplies 512
outer sites, worth one each. Occupancy at the probe itself is worth
512. Every occupied source sends 512 in total. Overlaps between small
exclusions on the outer shell would require z=h+t+u for two other
phases. Exclude such z in the binary choice of probe. The overlap
inequality from sparsegrid/mixed then seems to be sharp with strict
loss when the outer shell is occupied together with an inner root
odd to h.

1. Prove the local count, checking the two largest inner cardinalities
   separately and using Cauchy twice otherwise.
2. Select a probe for any seven sources. model.py is the experimental
   Walsh count on each binary rank at most five, also counting which
   phases are forced in an equality case. Try to make the proof by hand.
3. For any five, either the common even theorem applies or there is
   an odd plane and one further point. For each phase force antipodes
   in two suitably chosen frames by strictness. This should recover
   periods 2B directly. Use compactness and insertion to price local
   errors, including the contact deficit for four sources.
4. See whether multiple probes or pairwise compatibility of tight
   windows can handle more sources. Keep track of which arguments
   require a fixed grid.
