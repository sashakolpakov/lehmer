# Covering half the prime phase words with a quarter of the bits wrong

For a prime $`p`$ and $`x\in\mathbf F_p^\times`$, let $`n=\lceil\log_2p\rceil`$. For each seed $`h\in\mathbf F_p`$, form a binary word by writing down which semicircle contains $`hx^j/p\bmod1`$, for $`0\le j\lt n`$. Let $`C`$ be the fewest Hamming balls of radius $`\lfloor n/4\rfloor`$ needed to cover the words of at least half of the $`p`$ seeds. Seeds count with their multiplicities when words coincide. Write $`Y`$ for the number of distinct ordinary binary subset sums of $`1,x,\ldots,x^{n-1}`$. Along **every** sequence of such marks with growing primes,

```math
                 \liminf\frac{\ln C}{n}>0
                   \quad\Longleftrightarrow\quad
                 \liminf\frac{\ln Y}{n}>0.                              \tag{1}
```

Both implications have uniform quantitative bounds. One may choose each center among the observed words. One may also rotate the cuts arbitrarily at each site. In particular, deciding whether $`C\ge p^\epsilon`$ for one absolute $`\epsilon>0`$ at every sufficiently large prime in a density-one set and every $`x`$ of multiplicative order above $`\sqrt p`$ is equivalent to Lehmer's conjecture. The finite comparison below is unconditional for all multiplicative orders. [Original-width binary support criterion and prime quantifiers](../../solved-conjectures/research/lehmer-mahler-measure/one-prescribed-sign-sequence-detects-all-slow-finite-power-sums.md)

## Two bounds in the finite cyclic group

More generally take $`q\ge2`$ equal half-open arcs and fix $`0<b<1-1/q`$. Use radius $`\lfloor bn\rfloor`$. Let $`B`$ be the maximum number of sites whose binary subset sums are all distinct. For two independent uniform binary words, let $`e^{-E}`$ be the probability of equal sums. For all sufficiently large primes there are constants depending only on $`q,b`$ with

```math
                      cB-C_0\le \ln C\le C_1(E+1),\qquad E\le\ln Y.    \tag{2}
```

For the lower bound fix any candidate center word. Its mismatch set at each site is a rotate of the same arc of length $`a=1-1/q`$. A fixed trigonometric minorant of this arc with mean greater than $`b`$ shows that a word in the ball has, for some harmonic $`1\le l\le T`$, a phasor sum of magnitude at least $`c_2 n`$. There is a fixed phase shift at each site from the rotations and the chosen center. The constants and the degree are uniform. Either the real or imaginary part is large in magnitude.

Write $`X_j(h)=\cos(2\pi l h x^j/p+\phi_j)`$, allowing arbitrary $`\phi_j`$. On a dissociated mask $`A`$ one has $`\mathbb E_h\exp(t\sum_{j\in A}X_j)\le\exp(|A|t^2/2)`$ for real $`t`$. Indeed the chord on $`[-1,1]`$ bounds each exponential by $`\cosh t+X_j\sinh t`$. Orthogonality kills every nonconstant term in the product, by dissociation and $`p>T`$. Translate a maximal mask of size $`B`$ by each integer from $`1-n`$ through $`n-1`$, intersecting with the original window. Each mask is still dissociated because translation of exponents dilates the powers. Every site occurs $`B`$ times. Hölder on these $`2n-1`$ masks gives

```math
         \mathbb E_h\exp(t\sum_{j\lt n}X_j)\le
                         \exp\!\left(\frac{n(2n-1)t^2}{2B}\right).
```

Chernoff at level $`c_2 n/\sqrt2`$ and a union over the bounded list of signed trigonometric sums give ball probability at most $`C_2 e^{-cB}`$. Covering half the seeds proves the first inequality.

For the upper bound put $`F(g)=\prod_{j<n}\cos^2(\pi g x^j/p)`$. Fourier inversion gives $`\mathbb E_g F(g)=e^{-E}`$. The set $`G=\{g:F(g)\ge e^{-E}/2\}`$ has relative size at least $`e^{-E}/2`$. For every $`g\in G`$,

```math
        \sum_{j\lt n}\|gx^j/p\|_{\mathbf R/\mathbf Z}^2\le C_3(E+1),
```

since $`-\ln(\cos^2\pi t)\ge\sin^2(\pi t)\ge4\|t\|^2`$. For uniform $`h`$ the phase at each site is uniform on the prime grid. The fraction of starts for which a fixed displacement $`u`$ crosses any of its $`q`$ cuts is at most $`q(\|u\|+2/p)`$. Hence for each $`g\in G`$ the mean Hamming distance of the records at $`h`$ and $`h+g`$ is at most $`C_4q\sqrt{n(E+1)}+2qn/p`$.

If $`E+1\le c_3 n`$ choose $`c_3>0`$ small enough that this mean is at most $`bn/8`$ eventually. Markov's inequality, followed by averaging over $`G`$, shows that at least three quarters of the seeds $`h`$ have at least half of $`h+G`$ inside their own record ball. Each of these seeds is covered by a uniformly chosen seed center with probability at least $`e^{-E}/4`$. With $`\lceil 8e^E\rceil`$ independent centers the expected covered fraction is at least $`(3/4)(1-e^{-2})>1/2`$. Some choice therefore works. If $`E+1>c_3 n`$, using all observed words costs at most $`q^n`$, also giving (2). Finally Cauchy–Schwarz gives $`e^{-E}\ge1/Y`$.

To deduce (1), the family of lexicographically first binary representatives of the $`Y`$ endpoints shatters only dissociated site sets. Otherwise, on a shattered set choose the later of two equal-sum bit patterns, and replace it by the earlier one in its representative while preserving all outside bits. This contradicts the choice of representative. Sauer's inequality therefore gives $`Y\le\sum_{i=0}^B\binom ni`$. A positive lower bound on $`\ln Y/n`$ gives a positive lower bound on $`B/n`$, and (2) gives the required bound on $`\ln C/n`$. Conversely (2) implies $`\ln Y\ge(\ln C)/C_1-1`$. [Translated masks and binary shattering](../../solved-conjectures/research/lehmer-mahler-measure/one-positive-abel-trace-at-three-quarters-detects-slow-binary-subset-sums.md#an-upper-bound-from-dissociated-positions)

For hypothetical Salem sources tending to one there is a sharper value. Provided $`d\ln(2n)=o(n\ln M)`$, the logarithm of the minimum cover is asymptotic to $`(1-b/(1-1/q))\ln Y`$, even if the cover must reach every seed and all centers must be observed records. For two semicircles and radius $`n/4`$ this is $`\tfrac12\ln Y`$. The uniform positive lower exponent in (1) on the required high-order marks remains open. [Sharp count and observed-center bound](the-sharp-cost-of-too-few-arc-visits-at-a-salem-reduction.md#how-many-words-cover-the-observed-phase-records)

## Counting the exceptional primes in the published criterion

In Breuillard and Varjú's Theorem 4(c) logarithms are base two. Their exceptional prime has some $`x`$ of order at least $`(\log p)\log\log\log p`$ for which all binary polynomials of degree at most $`d`$ take at most $`p^\delta`$ values for every $`d\le\log p`$. These sets are nested. For odd $`p`$ the largest one is exactly the $`n`$-position cube count $`Y`$, since $`\lfloor\log_2 p\rfloor+1=n`$. The published assertion equivalent to Lehmer says that for **every** $`\epsilon>0`$ there is a $`\delta>0`$ for which the number of such primes up to $`X`$ is $`O_\epsilon(X^\epsilon)`$. [Published theorem and definitions, page 3](https://arxiv.org/pdf/1810.13363#page=3)

One can use the identical order cutoff and prime-count quantifiers with $`C\le p^\kappa`$ in place of $`Y\le p^\delta`$. Indeed for fixed sufficiently small $`u>0`$ and sufficiently large $`p`$, (2) implies $`Y\le p^u\Rightarrow C\le p^{A u}`$ and $`C\le p^u\Rightarrow Y\le p^{A u\ln(2/u)}`$ for an absolute $`A`$ at quarter distortion. The latter implication uses the shattering inequality and $`B=O(un+1)`$. Both exponent conversions tend to zero with $`u`$, which is exactly what the existential inner quantifier permits.

There is an elementary unconditional count in the other direction of counting. At each prime the number of multipliers with $`C\le K`$ is $`O((2+K)^{A'})`$, with an absolute exponent $`A'`$. In fact $`B\le C'(1+\ln K)`$. Choose the next larger integer $`m`$. If $`m\le n`$ the first $`m`$ powers cannot be dissociated. Thus $`x`$ is a root modulo $`p`$ of one of at most $`3^m-1`$ nonzero signed polynomials of degree below $`m`$. Each stays nonzero modulo $`p`$, so there are at most $`m3^m`$ such multipliers. If $`m>n`$, the trivial count $`p\le 2^n`$ suffices. Even a single such multiplier at each prime would leave every one of those primes in the published exceptional set. The first-return estimates likewise control the number of exceptional multipliers separately at each prime. [Typical first return at a prime](the-first-hamming-return-for-almost-every-prime-multiplier.md)
