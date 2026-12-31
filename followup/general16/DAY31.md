# General sphere packing in dimension sixteen · first-day checkpoint

December 30 at 20:23 UTC through December 31 at 20:05 UTC. The second day continues until January 1 at 20:23 UTC. This is a solo research log. Proofs below are drafts for mathematical review. A passing calculation checks its stated finite part.

## What applies to every packing

The target for unit balls is $\pi^8/(16\cdot8!)$, or number density $1/16$. **The unrestricted problem remains open.** The [seven-page proof and reproduction guide](tapered/README.md) give an upper ball density below **0.022327639050894**, about **1.518044** times the target. This reduces the previous project bound 0.022423511124468 by about 0.43%. The construction assigns every center a disjoint region of volume greater than 10.5396277948267 within radius $\sqrt3$. The target average is 16. The same proof gives extra volume for centers with a shortage of near contacts.

The [cubic weight theorem](power/quadratic/cubic.pdf) strengthens the counts throughout their first annuli. Two high-contact numerical arrays are excluded by an [additional exact inequality](angular/hinge/escape.md), but reoptimization largely absorbs it. Getting a count near 4320 would still leave a tail cost in the present transfer. I have paused that line.

## Three conditional advances worth reviewing

| Hypothesis remaining | What is proved and how | Where to start |
|---|---|---|
| A specific grid with integer squared distances, **both odd residues allowed** | Sharp for every subset of $K^*$ where $K=D_8^2\cup(D_8^2+\mathbf1/2)$. Counts moved from two sites to fourteen others balance exactly. The weighted count reduces to codes of length eight and 99,438 positive-cross comparisons. Periodic equality forces $2D_8^2$ periods. | [Six-page proof](integer/neighbor/neighbor.pdf), [checks](integer/README.md) |
| One weak sign of $\sin(\pi d/2)$ for every squared distance $d$, all $d$ rational with reduced denominators indivisible by four | Sharp, with a relative loss of at least $1/16000$ for a single noninteger distance squared. No common denominator or periodicity required. A dense subset forces its real test points onto a power-of-two grid. An odd multiple already lies in the same lattice. | [Mixed theorem and 57 checks](repeated/mixed/twice/finish/README.md), [half-integral reduction](repeated/half/cover/README.md) |
| Limiting diffraction supported near integer squared frequencies below 25 | Sharp for arbitrary, possibly nonperiodic packings along the averaging sequence. Two interacting directions shorten an off-grid frequency. The permitted tolerance is existential. | [Radius-five argument](inertia/paired/README.md) |

The last two hypotheses have not been deduced from density. Rational approximation alone preserves neither. The grid in the first row is a new test of the price of mixing both signs. The transfer uses the exact short directions of this grid. It does not apply to every packing with integer squared distances.

## Further checks and obstacles

* For one sign on [half of any integral lattice](repeated/fourth/zero/README.md), the result is sharp. This covers the zero polar rank case for quarter distances. A simultaneous compatibility lemma controls all qualifying real test points against a large half-integral squared subset. A uniform reduction of the two-adic denominator remains open.
* [Two finite Fourier programs](integer/torus/README.md) on $U/4U$ for $U=E_8^2,D_{16}^+$ have matching integer witnesses at about 1.2031 and 1.1942 times the target after rescaling. They show why removing the sign rule is difficult even for discrete grids.
* [Short reciprocal vectors](repeated/short/short.pdf) and [quarter-integral pairings](repeated/quarter/quarter.pdf) give other sharp spectral tests. Exact equality examples can have nonintegral pairings among their short visible frequencies.
* A useful byproduct is a [finite-field distance ratio theorem](repeated/mixed/field/ratios.pdf) for split quadratic spaces over odd fields. The threshold is strictly above the size of a maximal totally singular subspace.

## Next decision

Understand which grids the new local argument can cover, starting with the other forms of polar rank two and with extensions by another polar plane. Check what the periods forced at equality imply for odd pairs. Look for an averaged version where local counts are available away from an exact grid. The main obstacle for general density is to prove that failure of arithmetic structure incurs enough loss. The [notebook](NOTEBOOK.md) records failed tests as well as proofs, and [the priority file](QUESTIONS.md) tracks that decision.

All work is committed locally on `research/solo16` after `a55445c7` in the shared Git repository. This report is at `followup/general16/DAY31.md`.
