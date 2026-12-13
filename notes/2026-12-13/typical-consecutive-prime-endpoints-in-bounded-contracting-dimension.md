# Typical consecutive prime endpoints in bounded contracting dimension

Fix $`r`$. Let $`\alpha`$ be a nontorsion algebraic unit with at most $`r`$ conjugates strictly inside the unit circle, counting a complex conjugate pair as two real coordinates. Put $`H=\ln M(\alpha)`$ and let $`Y=\sum_{i<n} B_i\alpha^i`$ be a fair binary endpoint. There are constants $`c_r,C_r>0`$ such that, for sufficiently small $`H>0`$ and sufficiently large widths at each source,

```math
 \Pr\{Y+j\text{ is a binary endpoint for all integers }|j|\le c_r/H\}
 \ \ge\ 1-C_r e^{-c_r/H}.                                                  \tag{1}
```

This concerns the prescribed integer direction $`1`$ in every such reciprocal signature. No lower bound on the individual radial contractions or on angular separation is required. Every symmetric run has radius at most $`1/[2(1-e^{-H/r})]`$. Indeed the product of the contracting radii is $`e^{-H}`$, so one such radius $`\rho`$ is at most $`e^{-H/r}`$. Subtract a binary representation of $`Y-J`$ from one of $`Y+J`$ at that embedding to obtain $`2J\le\sum_{i<n}\rho^i`$. Consequently the typical radius in (1) has the correct order in $`H`$. The conclusions transfer to the original width $`n=\lceil\log_2p\rceil`$ at every sufficiently large reducing prime of each fixed source.

## A bound on a finite sequence of dual evaluations

Use the real contracting embedding and normalize its infinite Gram matrix to the identity. Write $`u_0`$ for the image of one, $`A`$ for multiplication by $`\alpha`$, and $`u_i=A^iu_0`$. In the actual stable dimension $`r'\le r`$,

```math
 \sum_{i\ge0}u_i u_i^{\mathsf T}=I,\qquad AA^{\mathsf T}=I-u_0u_0^{\mathsf T},
 \quad |\det A|=e^{-H},\quad
 b=\|u_0\|=\sqrt{1-e^{-2H}},\quad \|u_i\|\le b .
```

The real embedding uses real and imaginary parts at one member of each complex pair. The infinite Gram matrix before normalization is positive definite by the Vandermonde rank of the power columns. The displayed identities follow by shifting the Gram series and taking determinants. In particular $`\|A^{-1}\|\le e^H`$. [Stable normalization and multidimensional smoothing](../2026-12-09/when-a-slow-multiplier-has-many-indistinguishable-binary-prefixes.md#fourier-estimate-in-all-contracting-coordinates)

Fix $`K\ge1`$ and $`q=\lceil K/H\rceil`$. For $`f_i=\ell(u_i)`$ and any real linear functional $`\ell`$,

```math
 \max_{i\lt q}|f_i|\le\frac{C_{r,K}}q\sum_{i\lt q}|f_i|.                       \tag{2}
```

To prove this choose an index $`j`$ attaining the maximum and the direction towards the longer end of the word. For every positive stride $`l\le\lfloor(q-1)/(2r)\rfloor`$, the $`r'`$ successive sites $`j\pm kl`$ in that direction fit the word. The characteristic polynomial of $`A^{\pm l}`$ gives a recurrence expressing $`f_j`$ in terms of those values. For positive powers its coefficient sum before solving at the constant term is at most $`2^{r'}`$ and the constant term has modulus $`e^{-lH}`$. For negative powers the coefficient sum is at most $`2^{r'}e^{lH}`$ since it is bounded by the product of $`1+|\gamma|^{-l}`$ over contracting roots $`\gamma`$. Its constant term has modulus at least one. Thus in either direction the coefficients after solving are bounded by $`2^r e^{K+1}`$. Each site occurs for at most $`r`$ different strides in this sum. Averaging proves (2) for small $`H`$, with a constant depending only on $`r,K`$.

## Which translations the prefix can supply

Given its fair bits, the convex set of available changes to the prefix in the stable embedding is the zonotope

```math
 Z_W=\sum_{i\lt q}[0,(1-2B_i)u_i].
```

Let $`Z_q=\sum_{i<q}[-u_i/2,u_i/2]`$. For any fixed $`0<\delta<1`$, with probability at least $`1-C_{r,K,\delta}e^{-c_{r,K,\delta}/H}`$ one has $`(1-\delta)Z_q\subset Z_W`$. Its support function in direction $`\ell`$ is $`\frac12\sum|f_i|+\frac12\sum(1-2B_i)f_i`$. By (2), $`\sum f_i^2\le (C_{r,K}/q)(\sum|f_i|)^2`$. Hoeffding bounds by $`2e^{-c_{r,K,\delta}q}`$ the probability that the absolute signed part exceeds $`(\delta/2)\sum|f_i|`$. Use a $`\delta/2`$-net on the unit sphere of the norm $`\ell\mapsto\sum|f_i|`$; volumetric comparison gives a net of at most $`(1+4/\delta)^r`$ points. The power columns span when $`q\ge r'`$. The signed sum has norm at most one in this metric by the triangle inequality, giving the simultaneous conclusion.

By (2), $`Z_q`$ contains $`[-c_{r,K}q u_0,c_{r,K}q u_0]`$. In particular take $`K=1`$ and $`\delta=1/2`$ to supply the segment in (1). For any target $`j u_0\in Z_W`$, the fiber of its fractional flip coefficients inside $`[0,1]^q`$ has a vertex with at most $`r'`$ coordinates strictly between zero and one. Otherwise there is a nonzero null direction supported on those coordinates, contrary to extremality. Rounding the fractional entries to zero produces an actual replacement prefix $`W'`$ with

```math
 \bigl\|j u_0-\mathop{\mathrm{emb}}(W'-W)\bigr\|\le r b ,
```

where $`\mathop{\mathrm{emb}}`$ denotes the normalized contracting embedding, and $`W,W'`$ here stand for their algebraic prefix values.

## Transport of the residual on the original suffix

Write $`V=Y-W`$ and $`\nu`$ for its endpoint law. Its centered and scaled stable coordinate is $`u(v)=A^{-q}(2\mathop{\mathrm{emb}}(v)-\sum_{q\le i<n}u_i)`$. This is subgaussian with variance proxy at most one in every unit direction under $`\nu`$. Let $`U=\sum_{i\ge0}u_i(2B_i-1)`$, and let $`g`$ be the density of $`U+\tau A^{-q}G`$ for a standard Gaussian $`G`$ and $`\tau=e^{-a_r/H}`$ with $`a_r>0`$ sufficiently small. Put $`G_v=g(u(v))`$. For some $`\delta_*,\gamma>0`$ depending on $`r,K`$, every prefix power $`a_i=\alpha^i`$ satisfies

```math
 \sum_{\rm central}\frac{2G_vG_{v-a_i}}{G_v+G_{v-a_i}}
 \left|\frac{\nu(v)}{G_v}-\frac{\nu(v-a_i)}{G_{v-a_i}}\right|
 \le e^{-\gamma/H}.                                                       \tag{3}
```

The sum uses edges with both coordinates of norm at most $`\delta_*/\sqrt H`$ and is over the additive power lattice. The constants are uniform at fixed $`r,K`$. Here are the analytic details that allow the scalar transport proof to apply.

* The covariance of the added noise lies between $`\tau^2 I`$ and $`e^{2K+2}\tau^2 I`$. Under exponential tilts $`\|t\|\le c_r/\sqrt H`$ the stable sign sum has covariance bounded above and below by constant multiples of $`I`$, using $`\|u_i\|\le b`$. For $`\|\xi\|\le c/b`$ the modulus of the centered tilted Fourier transform is bounded by $`e^{-c'\|\xi\|^2}`$. At larger frequencies use the first $`l`$ at which $`\|(A^{\mathsf T})^l\xi\|\le c/b`$. The crossing norm is at least $`e^{-H}c/b`$, all suffix phases are small, and their squared sum equals that norm squared. This yields the bound $`e^{-c'/H}e^{-\tau^2\|\xi\|^2/2}`$, including the Gaussian. These estimates are uniform in the roots and apply without a tilt as well. Taking $`(r+1)a_r<c'/2`$ bounds the density and its gradient uniformly by Fourier inversion.
* For $`\|y\|\le\delta_*/\sqrt H`$ tilt so the mean is $`y`$. The covariance lower bound gives $`\|t\|\le C_r\|y\|`$ by minimizing the tilted convex objective on the ball. On bounded Fourier sets the centered tilted transforms differ by $`o_r(1)`$ from their matched Gaussians because $`\sum\|u_i\|^3\le b\,r`$. The same integrable Fourier bounds, with $`r`$ fixed, bound the tilted density at its mean below uniformly. Undoing the tilt gives $`g(y)\ge c_r e^{-C_r\|y\|^2}`$.
* From the native endpoint form its centered stable coordinate and add an independent $`A^n U'`$ and independent $`\tau G`$, obtaining $`Z`$. The prefix information in $`Z`$ is $`qH+h_{\rm diff}(U+\tau G)-h_{\rm diff}(U+\tau A^{-q}G)`$ by self-similarity. The multidimensional Fisher estimate in the reference gives bounded Fisher information for all intermediate noise covariances between $`\tau^2 I`$ and $`e^2\tau^2 I`$ at a sufficiently small $`a_r`$. This covers the covariance enlargement up to $`e^{2K+2}\tau^2 I`$: along the positive covariance segment, first stay within the smaller range or use the fact that convolution with an additional independent Gaussian can only decrease the Fisher matrix. In fact the bound at the smallest covariance already suffices along the whole segment. The Gaussian entropy derivative therefore bounds the differential entropy difference by $`O_{r,K}(\tau^2)`$. The native lattice entropy estimate and decreasing finite entropy increments give $`\limsup_n I(W;Y)\le qH`$. Thus $`I(W;Y\mid Z)`$ is exponentially small for large $`n`$. [Fisher and prefix information estimates](../2026-12-09/when-a-slow-multiplier-has-many-indistinguishable-binary-prefixes.md#fourier-estimate-in-all-contracting-coordinates)
* Conditioning on all other labeled prefix bits gives binary conditional loss at most $`I(W;Y\mid Z)`$. Subtract the known prefix. As in the scalar suffix comparison, the true and unnoised reference sign scores are differences divided by sums for the pairs $`(\nu(v-a_i),\nu(v))`$ and $`(G_{v-a_i},G_v)`$. Conditional Pinsker bounds the true score's mean absolute discrepancy from the noisy score. The latter is evaluated at the two displayed vector arguments plus a common displacement of law $`A^{n-q}U'+\tau A^{-q}G`$. For fixed source the first term tends to zero in mean as $`n\to\infty`$. On a central ball enlarged by one the reference score has Lipschitz constant $`C_r e^{C_r\delta_*^2/H}`$ by the density and gradient bounds. Choosing $`\delta_*`$ small after $`a_r`$ makes evaluation at the unnoised coordinates cost exponentially little on central edges. Multiplying the discrepancy by the two endpoint masses gives (3). [Exact scalar score and cancellation](multiplicities-at-macroscopic-integer-translates-of-a-fair-salem-sum.md#controlling-the-change-of-suffix-probabilities-at-each-prefix-power)

The residual $`j-(W'-W)`$ is a sum of at most $`|j|+q=O_{r,K}(1/H)`$ signed prefix powers. Their stable vectors have length at most $`b`$ and total of norm at most $`rb`$. They have an ordering with every partial sum bounded by $`C_{r,K}`$. To see this for $`m`$ nonempty terms, subtract the mean vector from each term, so they sum to zero and each has norm at most $`2b`$. At each step choose a remaining centered term whose inner product with the current partial sum is nonpositive, which exists since the remaining sum is the negative current partial sum. The squared norm increases by at most $`4b^2`$ per step. Restoring the means costs at most $`rb`$ and $`2b\sqrt m=O_{r,K}(1)`$. The empty path requires no bound.

Take starts $`\|u(V)\|\le\delta/\sqrt H`$ for small $`\delta>0`$. A fixed Euclidean net and subgaussianity bound the omitted mass by $`C_r e^{-c_{r,\delta}/H}`$. Every coordinate encountered on the reordered path has norm at most $`2\delta/\sqrt H`$ when $`H`$ is small, since $`2\|A^{-q}\|\le2e^{K+1}`$. Choose $`\delta`$ so the reciprocal density on this smaller band is at most $`e^{\gamma/(4H)}`$. Sum the absolute differences of $`\nu/G`$ along the path, with initial weight $`G_v`$. Translation at each step is injective, and (3) bounds the sum over central starts by $`O_{r,K}(H^{-1}) e^{-3\gamma/(4H)}`$ times the supremum of $`g`$. Whenever $`\nu(v)>0`$ and the translated endpoint is missing from the suffix, the total absolute difference times $`G_v`$ is at least $`\nu(v)`$. Thus the probability of such a missing endpoint is exponentially small. Conditional on the prefix, each chosen path is fixed independently of the sampled suffix. Summing over $`O_{r,K}(1/H)`$ target integers proves (1).

## The radial constant when all stable radii contract at comparable rates

Suppose in addition that each contracting radius is at most $`e^{-\sigma H}`$ for some fixed $`\sigma>0`$. Put $`Z_\infty=\sum_{i\ge0}[-u_i/2,u_i/2]`$ and let $`J_*=\sup\{t\ge0:t u_0\in Z_\infty\}`$. Every symmetric run has radius at most $`J_*`$ by subtraction of its two extreme words. For every fixed $`\eta>0`$, with probability $`1-C_{r,\sigma,\eta}e^{-c_{r,\sigma,\eta}/H}`$ the radius is at least $`\lfloor(1-\eta)J_*\rfloor`$. This sharpens the constant in (1) for the stated class.

To see this put $`m=\lceil 1/H\rceil`$ and $`B=A^m`$. It has operator norm at most one and spectral radius at most $`e^{-\sigma}`$. In a complex Schur triangularization, every product contributing to an entry of $`B^k`$ uses at most $`r-1`$ strict upward transitions. The other factors are diagonal of modulus at most $`e^{-\sigma}`$. Counting these paths yields $`\|B^k\|\le C_{r,\sigma}(1+k)^{r-1}e^{-\sigma k}`$. For all $`\ell`$ the omitted support function beyond $`L m`$, without the factor one half, is at most

```math
 \sum_{i\ge Lm}|\ell(u_i)|
 \le \sqrt m\,\|\ell\|\sum_{k\ge L}\|B^k\|,\qquad
 \sum_{i\ge0}|\ell(u_i)|\ge\|\ell\|/b .
```

The first bound follows by Cauchy–Schwarz on each block and the infinite Gram identity. The second divides the sum of squares by its largest possible summand in absolute value. Since $`b\sqrt m`$ is bounded, choose $`L=L(r,\sigma,\eta)`$ so $`(1-\eta/3)Z_\infty\subset Z_{Lm}`$. The prefix zonotope balance with $`q=Lm`$ then captures $`(1-\eta)Z_\infty`$ inside $`Z_W`$ with exponentially high probability. The radial parameter is $`O_r(1/H)`$ by the contracting conjugate bound, so the preceding rounding and transport apply simultaneously to the indicated integers. More generally the same proof works for prescribed algebraic translations whose stable images are in this contracted zonotope and which are sums of $`O(1/H)`$ signed prefix powers, with a union bound over any polynomial-size menu.

At an original-width reducing prime, the sums and their comparisons with the specified integer shifts are faithful at all sufficiently large primes of this fixed source. A nonzero shifted difference has norm at most $`(n+O_r(1/H))^{\deg\alpha}e^{(n-1)H}<p`$ since $`H<\ln2`$ here. Native and intrinsic prime runs therefore have the same radius. The bounds constrain a hypothetical small-measure sequence; a uniform lower bound on $`H`$ is still open.
