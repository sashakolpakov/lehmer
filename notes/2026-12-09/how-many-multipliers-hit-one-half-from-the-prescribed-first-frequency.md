# How many multipliers hit one half from the prescribed first frequency?

At a prime p take n=⌈log₂ p⌉. Fix any nonzero seed a, in particular a=1, before varying the multiplier x over the p−1 nonzero residues. Put

    Sₛ(x)=n⁻¹ Σ_{j=0}^{n−1} cos(2πa x^(s+j)/p),     λₛ(x)=1−Sₛ(x).

For T=⌈2p^{1/4}⌉ let Hₜ(x) be the fraction of 0≤s<T with λₛ(x)≤1/2+2/n. At every sufficiently large prime the following hold uniformly in the prescribed seed.

* The mean of Hₜ(x) over x is at most C p^(−1/6). At most O(p^(5/6+ε)) multipliers have Hₜ(x)≥p^(−ε) for any fixed 0<ε<1/6. The same bounds hold for the fraction in the narrower band [1/2,1/2+2/n].
* For T=⌈2p^{3/16}⌉, all but O(p^{79/80}) multipliers have λₛ(x)>1/2+2/n at every one of the first T samples.

The first frequency in both statements is exactly a. We count all multipliers at each prime and make no assumption about the distribution of primes. A union bound extends the second statement to any preassigned p^η seeds with exceptional count O(p^{79/80+η}). The exceptional set for a single seed may depend on it.

## The moment over multipliers at a given position

For 0<v<1, 0<κ<1/2, T=⌈2p^κ⌉, and t>0 fixed define

    R(t,v,κ) = min{t[1+ln(v²/t)]/ln 2,  1/2−κ+2t ln(v)/ln 2}.             (1)

Uniformly at s<T the fraction of multipliers with Sₛ(x)≥v−O(1/n) is at most p^(−R(t,v,κ)+o(1)) when R is positive. The constant in O(1/n) is fixed. To prove this, drop the first summand even when s>0. It costs at most 1/n and leaves m=n−1 distinct positive powers, from s+1 to s+n−1. Expand the 2k-th moment of their normalized cosine sum at k=⌊t m⌋. The ordered selections of signed powers have nonnegative weights summing to one. If the total signed coefficient at every exponent is zero, their sum of weights equals the 2k-th moment of m independent uniform-circle cosines averaged with factor 1/m. Otherwise the phase is a nonconstant polynomial in x modulo p: its degree is ≤s+n−1<p and its nonzero coefficients before multiplication by a have absolute value at most 2k<p. Its normalized complete exponential sum over x≠0 has modulus at most ((s+n)√p+1)/(p−1). [Weil's bound for additive polynomial sums, Theorem 3](https://www.math.toronto.edu/swastik/courses/finitefields-F23/polycharsum.pdf#page=5)

The independent moment is at most (2k)!/(4^k k! m^k). Indeed the generating series for one cosine is Σ_{h≥0}(z²/4)^h/(h!)², coefficientwise bounded by exp(z²/4). Raise both sides to the m-th power and compare the coefficient of z^{2k}. Stirling's estimate thus bounds the normalized independent moment by C exp(k ln(k/(em))) since the square-root prefactors in the factorial ratio have bounded ratio. Adding the Weil error gives a bound on the actual moment at this very starting exponent. The ordinary 2k-th moment test at threshold v−O(1/n) gives (1) since m=ln p/ln 2+O(1).

At κ=1/4, v=1/2 and t=1/24 the two exponents before the minimum are (1+ln 6)/(24 ln 2)>1/6 and 1/6. Average over the indicated s and apply Markov over x. At κ=3/16 and t=1/18 they are (1+ln(9/2))/(18 ln 2)>0.2006 and 29/144>0.2013. Both exceed 3/16+1/80=1/5. Summing the individual hitting probabilities over all T positions proves the second assertion. At these fixed parameters, rounding k and m changes the logarithm of the independent term by O(1), and replacing the threshold by v−O(1/n) costs a bounded factor. The factor 2 in T also enters only the prefactor.

## What this leaves at the original prime

For x of order ≥√(p/log₂ p), let b be the largest number of its n powers with distinct binary sums. The [thin-band estimate](counting-power-cayley-eigenvalues-at-a-fixed-cutoff.md#counts-in-individual-bands-of-width-2n) guarantees at least one hit on each interval of length ⌈2p^{3/16}⌉ whenever b/n is sufficiently small. Thus the second set of exceptions contains every such small-rank multiplier at every sufficiently large prime. The count here gives additional information about the prescribed trajectory even at multipliers already known to have large rank. A power bound on the number of exceptional multipliers at a prime still allows one exceptional multiplier at every prime; excluding that possibility at the required density is open.


The shorter-interval assertion has genuine exceptions at high order. For x=2 or −2 and seed 1, λ₀=O(1/n) at every odd prime. Indeed 1−cos y≤y²/2 and Σ_{j<n}(2ʲ/p)²≤4/3. The overlap bound λₛ≤λ₀+2s/n shows that at least n/4−O(1) initial samples satisfy λₛ≤1/2. More generally, for a represented by a positive integer ≤p^η with fixed η<1/4, the first n−⌈log₂ a⌉ terms at s=0 have bounded total deficit by the same geometric-series estimate, and each other term costs at most two. Hence λ₀≤2η+O(1/n)<1/2 uniformly in these seeds. At primes with ordₚ(2)>√p, on either multiplier 2 or −2 the average of Sₛ on the first ⌈2p^κ⌉ shifts tends to zero for every fixed 0<κ<1/2 by Bourgain's estimate (the order of −2 is at least half that of 2). A crossing into [1/2,1/2+2/n] therefore occurs for every such seed. The primes with ordₚ(2)>√p have density one. [Order theorem of Erdős and Murty](https://mrammurty-ai.github.io/erdos-ram.pdf) · [Incomplete orbit estimate](https://www.numdam.org/item/10.1016/j.crma.2004.06.013.pdf#page=5)
