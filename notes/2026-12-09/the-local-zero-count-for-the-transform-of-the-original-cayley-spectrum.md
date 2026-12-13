# The local zero count for the transform of the original Cayley spectrum

Let \(p\) be prime, \(1\le n<\operatorname{ord}_p(x)/2\), and let \(r\) be the largest number of the original \(n\) positions with distinct binary subset sums. Put \(\delta=r/n\). The \(p\) eigenvalues of the normalized additive Cayley graph Laplacian are \(1-X(\xi)/n\), where
\[
 X(\xi)=\sum_{j<n}\cos(2\pi\xi x^j/p),\qquad
 G(z)=\frac1p\sum_{\xi\in\mathbb F_p}\exp(z X(\xi)).
\]
Write \(a=\min_\xi X(\xi)/n\). In particular \(1-a\) is the largest eigenvalue of this Laplacian. The zeros counted below are those of its entire spectral transform \(G\).

Take any \(t>0\) with \(t/\delta\to\infty\), including scales \(t\to0\) along slow multipliers. Put \(e=(\delta/t)\ln(2+t/\delta)\). For each \(B>0\), uniformly for \(-B\le u<v\le B\), the local count with multiplicity is
\[
 \frac{\#\{\rho: G(\rho)=0,\ |\Re\rho|\le Bt,\ ut\le\Im\rho\le vt\}}{nt}
       =\frac{1-a}{2\pi}(v-u)+O_B(\sqrt e).                            \tag{1}
\]
The same formula holds restricting \(|\Re\rho|\le t\sqrt e\). In particular for \(0\le u<v\le B\) the number in the circular annulus \(ut<|\rho|\le vt\), divided by \(nt\), is \((1-a)(v-u)/\pi+O_B(\sqrt e)\). Outside a strip of width \(t\sqrt e\) the normalized count in the bounded disk is \(O_B(\sqrt e)\); inside it, replacing \(|\rho|\) by \(|\Im\rho|\) changes the scaled radius by at most \(\sqrt e\). Applied on slightly enlarged and reduced intervals, the rectangle bound proves the annular formula, including \(u=0\).

The full regularized sum satisfies
\[
 \frac1{nt}\sum_{G(\rho)=0}\frac1{1+|\rho/t|^2}
                 =\frac{1-a}{2}+o(1) \qquad(t/\delta\to\infty).         \tag{2}
\]
The separation of scales removes the unspecified multiplicative constants from the earlier annular estimates. It also gives a leading term in ordinate intervals whose length can be \(o(t)\), provided it exceeds the absolute error scale \(t\sqrt e\) by a diverging factor. [Earlier annular count and real-axis estimates](annular-zero-counts-for-the-transform-of-the-power-cayley-spectrum.md#concentration-in-any-fixed-angular-sector-at-each-scale)

## Why the spectral diameter sets the density

Put \(U(z)=(nt)^{-1}\ln|G(tz)|\) and \(H(z)=\max(\Re z,a\Re z)\). Then \(U\le H\), since every exponent \(X(\xi)/n\) lies in \([a,1]\). At \(z=1,-1\) the differences \(H-U\) are \(O(e)\). Indeed at a maximizing frequency for \(X\) or \(-X\), the loss at either translate by a frequency \(s\) is at most \(2(n-X(s))\), by adding the two nonnegative losses and applying the cosine addition formula. The fraction of \(s\) with \(X(s)/n\ge1-z_0\) is at least \(\exp[-C r\ln(2/z_0)]\) for \(0<z_0\le1/2\). Use \(z_0=\min(1/2,\delta/t)\) and integrate the real exponential on these translates. [Frequency count at a fixed cutoff](counting-power-cayley-eigenvalues-at-a-fixed-cutoff.md)

In each half-plane the deficit \(H-U\) is superharmonic and nonnegative. Its two center bounds yield the strip area and off-axis zero estimates (5) and (6) of the companion proof, with \(\epsilon=e\). For (6) the disk Jensen argument is applied on the right to \(G(tz)\exp(-ntz)\) and, after reflecting to the right, to \(G(-tz)\exp(natz)\). Both are bounded by one. The jump in the normal derivative of \(H\) at the imaginary axis is now exactly \(1-a\). Integration against the same smoothed rectangle test yields (1). Finally \(G(0)=1\) and \(\ln|G(z)|\le n|z|\); applying Jensen at \(2s\) gives \(O(ns)\) zeros of radius at most \(s\). Dyadic summation beyond \(Bt\) costs \(O(1/B)\) in (2). The integral of \((1-a)/(2\pi(1+y^2))\) on the line is \((1-a)/2\). [Quantitative strip and summation arguments](the-zero-density-of-the-even-binary-collision-polynomial.md#from-two-real-values-to-the-imaginary-zero-density)
