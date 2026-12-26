These are exploratory scripts for a modified packing rule. They are outside the certificate.

* `angles.py` compares angular spacings in binary negative triples.
* `arc_explore.py`, `negative.py` and `negflex.py` try static or moving subarcs. Their basic LP does not charge the interference caused by an integral neighbor tightly enough.
* `shape.py` and `restricted.py` test a pointwise radial envelope from a single integral direction, without or with the Hamming restrictions. The unrestricted envelope is inadequate.
* `trycone.py` searches numerically for violations of capped sums of radial cone weights. It finds objective above two for the squared-distance signature $(1/4,1,5/4)$ on labels with multiplicities $(2,2,1)$. This search is motivational only.
