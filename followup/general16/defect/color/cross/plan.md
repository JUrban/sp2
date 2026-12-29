# Can we make the cosine test nonpositive on an entire ray?

December 29, 07:10 UTC. Normalize the spectra $g,h$ from [the parity paper](../color.pdf) by their common mass $8\pi$ at zero. Seek $\widehat z(0)=1$ with $0\le \widehat z\le g$ and $z(\sqrt n)\le 0$ at every real $n\ge R$. The stronger target has $h$ in place of $g$. Either function by itself would be a Cohn--Elkies test at separation $\sqrt R$. The upper constraint is what would allow using it for cross interactions while keeping the main test sharp.

If this works one can divide a packing into any number of pieces. Only pairs from different pieces require squared distance at least $R$. Inside each piece alone it suffices to have even squared distances, or the interval rule in the parity paper. With the stronger target the internal tests can include colors or marks. Can we beat the separation $6.8$ used for [pieces of Barnes--Wall](../../../localcell/pieces/pieces.pdf) while allowing more general pieces? Another use would assign a cost to each large component of the graph of short distances. At general density, unmarked clusters with an internal sign excess still need a separate argument.

## Trial functions

Use the factor $4\sin^2(\pi s)$ where $s$ is squared frequency. For $s>1$ take it times a Laplace integral starting at $a>0$, with weights linear in $t$, or linear times $e^{\pi t}$. Both have zero second difference at imaginary step $2i$. Thus the transform from frequency to space is an integral along a vertical interval through $a$, by moving both shifted rays back to the real axis. The result is entire after multiplication by the sine square. The weight proportional to $t$ supplies the normalization at zero.

Also try complex Gaussian corrections and a negative term with weight $1/t$. Moving the two rays leaves a positive correction $8/(t(t^2+4))$ besides the vertical intervals for this term, which can fix the sign at infinity. First check whether the new inequalities are plausible on finite samples.
