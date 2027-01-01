# Counting on selected translates of Barnes–Wall

[Ten-page proof](phasecover.pdf) · [TeX](phasecover.tex) · [Independent integer test](cross.py) · [Output](cross.log)

For unit balls in sixteen dimensions let $B$ be Barnes–Wall with minimum distance two, and let a phase be one of the $256$ translates of $B$ on $G=B^*$. Occupation within a phase is arbitrary.

* **Any seven phases** give the sharp density bound $\pi^8/(16\cdot8!)$. No periods required. The proof is by hand.
* **Any five** give rigidity at periodic equality and local stability. Every periodic optimum has periods $2B$ and even squared distances. At density $(1-\epsilon)/16$ for the centers, the frequency of any odd displacement $d$ from a given phase is at most $C(1+|d|)\epsilon$. The constant here is existential. The [midpoint paper](../lift/midwindow.pdf) gives a separate explicit constant 10 for squared distance five.
* A finite packing on **any six** phases injects into any given phase using displacements of length at most $\sqrt3$. With **four** source phases the lower bound of $256|P|$ for the number of grid sites covered by these closed balls gains a positive multiple of the total contact deficit.

The key is to choose *where* to count. At most one phase sends weight from squared distance three. A further condition on the receiver prevents the exclusion overlaps in the [two-shell example](../../../sparsegrid/mixed/README.md). Strictness then forces reflections in certain directions. For any seven labels the choice works by a binary quadratic argument. The entire binary three-space of polar rank two gives an eight-label obstruction to this selection lemma. This leaves the general grid problem open.

The density proof uses only the grid facts in [the plane paper](../phaseplanes.pdf) and [the two-shell paper](../../../sparsegrid/mixed/mixed.pdf). For the equality statement also see the [even-part paper](../../../sparsegrid/even/even.pdf) and [finite Fourier test](../../../sparsegrid/torus.pdf). The contact bonus uses the [shell law](../../classstar/shelllaw.pdf) and [available contact bound](../../turn/turn.pdf).

## Cross-check

Run `python -B cross.py` in Python 3.10 or later using just the standard library. It enumerates 907,712 labeled forms and configurations in affine dimensions three through five, without relabeling reductions. The output tabulates the largest number of admissible choices for a single pattern of outer labels in each case. In dimensions three and four the singleton test discards the whole affine hull. The code only cross-checks the hand proof, which also handles dimension six. The separate `model.py` uses NumPy and frame relabeling to explore which phases a single receiver forces at equality.
