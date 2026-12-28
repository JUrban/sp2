# From spectral shells to periodic packings

[Six-page paper](chirp.pdf) · [LaTeX](chirp.tex) · [Related proof for the full alternating intervals](../intervals/README.md)

For a translation bounded measure $\mu$ in any Euclidean dimension, consider the set $E$ of limiting residues $a|\xi|^2\bmod 1$ on its distributional spectrum as $|\xi|\to\infty$, for fixed $a>0$. If $E-E$ misses any point of the circle, the Fourier transform of the measure with masses $|\mu(\{p\})|^2$ is a translation bounded measure. In particular this recovers the Fourier transform itself for counting measures. The proof uses a smoothed Fresnel transform, takes squared magnitudes and recovers time zero by Fourier interpolation outside the difference set. The correlation at every nonzero time has a bounded measure as its transform up to a vanishing distributional error. This gives the conclusion at zero.

For a separated set the theorem of Kolountzakis or Meyer, as stated in [Favorov, Theorems 1 and 4](https://matstud.org.ua/texts/2016/46_2/189-195.pdf), then implies a coset description. Poisson summation eliminates the lower ranks. Recurrence along generic rays gives rationality and shows that the limiting residue set already contains every residue, even at bounded frequencies.

In dimension 16, if the distance of the squared frequencies to the integers tends to zero at infinity, this proves **exact periodicity** and sharp upper density at separation two. If the spectral support lies on integer spheres everywhere, Theorem 1 and the [signed Fourier paper](../visible/visible.pdf) suffice without any external coset theorem. This resolves the possible exceptional regions left by the [integer support paper](../shells/shells.pdf). The proof of Theorem 1 is independent of the packing estimates and is valid for measures with non-atomic parts.

The next paper uses linear amplitudes under a different hypothesis. It needs no gap in the difference set and makes stronger use of the packing geometry. See its [exact phase checks](../intervals/README.md).
