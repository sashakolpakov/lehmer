# A long-power obstruction for Salem occupancy

For a Salem number $`\beta`$ of degree $`d=2s+2`$ put $`H=\ln\beta`$. For $`i\ge1`$ write $`L_i=d^{-1}\log(K_{2d}(\beta^i)/|S_{2d}(\beta^i)|)`$ using each power's own order. There are absolute constants $`c,c',d_0>0`$ such that every degree $`d\ge d_0`$ Salem number satisfies
\[
 \liminf_{N\to\infty}\frac1N
 \#\{1\le i\le N:L_i\ge iH+c\ln d-2\ln2\}\ge c'.
\]
The limit is taken at each fixed source. No rate uniform in the source or its degree is asserted.

In the independent torus model let $`X_j=2\sum_{a=1}^s\cos(j\theta_a)`$, with independent uniform angles. For every $`j\ge1`$, independence across $`a`$ gives $`\mathbb E X_j^2=2s`$ and $`\mathbb E X_j^4\le C d^2`$. Take $`J=\lfloor d^{1/4}\rfloor`$, $`S=\sum_{j\le J}|X_j|^2/j`$, and $`T=\sum_{j\le J}|X_j|`$. Consequently $`\mathbb E S\asymp d\ln d`$, $`\mathbb E S^2\ll d^2\ln^2 d`$ by Cauchy–Schwarz even for correlated $`j`$, and $`\mathbb E T\ll J\sqrt d`$. Paley–Zygmund and Markov give a fixed positive probability of the open event $`S>c_0d\ln d,\ T<d/8`$ for all large $`d`$.

The neutral angles of an actual Salem number are jointly equidistributed on this torus under integer powering. Indeed, in a multiplicative relation between one representative from each inverse pair, conjugate any specified representative to $`\beta`$. Every other representative then stays on the unit circle because the preimage of $`\beta^{-1}`$ was the omitted inverse. Absolute values force the corresponding exponent to vanish. Weyl's criterion applies. The open event therefore recurs with positive lower density. At power $`i`$ its folded power traces equal $`X_j+2e^{-ijH}`$; for large $`i`$ at fixed $`d`$ the perturbation tends uniformly to zero through $`j\le J`$. In the finite unitary transport bound take $`k=d`$, $`\varepsilon=1`$, obtaining $`\log D_d(P_i)\ge2diH+c_1d\ln d`$ on this event. Finally $`K_{2d}\ge\sqrt{D_d(P_i)}`$ by the top summands of the integral zonotope Ehrhart formula, whereas $`|S_{2d}|\le4^d`$. This proves the claim. The exponents supplied by equidistribution need not lie in any given bounded-height interval.
