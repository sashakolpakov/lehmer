# Counting power Cayley eigenvalues at a fixed cutoff

Let p be prime, 1≤n≤ordₚ(x), and give each of the 2n labelled steps ±xʲ for 0≤j<n equal weight in the additive Cayley graph of the prime field. Let b be the largest number of those n original positions whose binary subset sums are distinct. Its normalized Laplacian has eigenvalues

    λ(ℓ) = 1−n⁻¹ Σ_{0≤j<n} cos(2πℓxʲ/p),       ℓ∈𝔽ₚ.

Write N(λ) for the number ≤λ, with multiplicities and including the trivial eigenvalue. For absolute constants c,C>0 and every 0<λ<1,

    exp(−C b ln(2/λ)) ≤ N(λ)/p ≤ C exp(−c(1−λ)² b).                           (1)

At λ=1/2 this determines b within fixed factors, up to an absolute additive constant, by ln(p/N(1/2)). There is no degree, arithmetic source, or random sign in the count.

The lower bound also holds for an arbitrary list of jumps in a finite abelian group, with Haar probability on its dual and b≥1. Sample M positions independently with replacement. The sampled list has binary rank at most b since a dissociated sublist cannot use the same site twice. There are at most Σ_{i≤b}binom(M,i) distinct binary sums on it. Indeed take the lexicographically first binary representative of each sum. A shattered set of coordinates in these representatives must be dissociated, since a collision on those coordinates would allow the later pattern to be replaced by the earlier one. Apply the binary Sauer bound. For M≥2b this gives at most (eM/b)ᵇ sums, so two independent fair binary words on the sampled list collide with probability at least (b/(eM))ᵇ.

Fourier inversion identifies that collision probability with the full-frequency mean of the product of cos²(πℓxʲ/p) over the sampled sites, with repeated draws appearing repeatedly. Average over the M draws. The resulting function is K(ℓ)=(1−λ(ℓ)/2)^M, whose full mean is at least (b/(eM))ᵇ. It lies between zero and one, and is at most exp(−Mλ/2) off the target set. Take M=⌈A b ln(2/λ)/λ⌉ with a sufficiently large absolute A. Then exp(−Mλ/2)≤(b/(eM))ᵇ/2. The resulting lower bound is even (cλ/ln(2/λ))ᵇ for an absolute c>0.

For the upper bound let S=1−λ(ℓ), and clip each of the T=2n−1 translates of a largest dissociated mask to the original window. Write Dₜ for the resulting masks. Each site occurs b times and every Dₜ is still dissociated. For 0≤v≤1/2 and |y|≤1 we have exp(vy)≤exp(Cv²)(1+vy). On each Dₜ the product of the linear factors with y=Re χⱼ has full mean one by dissociation. Apply Hölder with all exponents T to the T masks, and use Σₜ|Dₜ|=nb. This gives E exp(v nb S/T)≤exp(Cv² nb/T). Exponential Markov with v a small constant times 1−λ proves the second inequality in (1).

## On one multiplicative orbit interval

Now take n=⌈log₂ p⌉ and fix 0<κ<1/2. Sample at ℓ=a xˢ, for a≠0 and s uniform on any interval I of consecutive exponents with 2p^κ≤|I|≤ordₚ(x). There exists a single λκ∈[1/2,1), depending only on κ, such that for all sufficiently large p

    exp(−Cκ b) ≤ Pr_I{λ(a xˢ)≤λκ} ≤ Cκ exp(−cκ b).                      (2)

More generally, for 0<λ<1, any prescribed target ℓ₀, and the incomplete-sum exponent γ=γ(κ)>0, the fraction with λ(a xˢ−ℓ₀)≤λ is at least exp(−Cb ln(2/λ))−p^(−γ). The kernel K above has nonnegative additive Fourier coefficients summing to K(0)=1, since each factor is the average of squared cosines. A translate retains Fourier coefficient one-norm one. Its mean on I differs from its full mean by at most p^(−γ), by [Bourgain's estimate for incomplete geometric progressions](https://www.numdam.org/item/10.1016/j.crma.2004.06.013.pdf#page=5). Subtract the same off-target estimate. In particular at λ=1/2 the lower bound is at least half exp(−Cb) whenever b≤δκ n for a sufficiently small δκ>0. On I, each product used in the upper-bound proof of (1) has mean at most 1+Δ(1+v)ᵇ, with Δ≤p^(−γ). Taking v=cκ(1−λ) with cκ sufficiently small makes this at most two. The same Hölder argument gives the stated upper bound uniformly for every fixed λ<1.

For b≥δκ n, choose a dissociated set D of size b and set R=∏_{j∈D}(1+r Re χⱼ) where χⱼ(ℓ)=exp(2πiℓxʲ/p). Take a small fixed r>0 such that (1+r)^n≤p^(γ/2). The full mean of R is one, all its Fourier coefficients are nonnegative, and the full mean of R times S=n⁻¹Σⱼ Re χⱼ is at least rb/(2n) from the b linear terms alone. The interval means of R and RS differ from their full means by at most p^(−γ)(1+r)^b. Hence E_I R≤2 and E_I RS≥rδκ/3 for large p. Since R≤(1+r)^b, splitting the last integral at S=rδκ/12 shows that at least a fraction (rδκ/6)(1+r)^(−b) of starts has S≥rδκ/12. Taking λκ=1−rδκ/12 proves (2). A threshold closer to zero on an arbitrary long orbit interval would require more information at the large-rank marks.

At the original width n=⌈log₂ p⌉, binary support is between 2ᵇ and the binary Sauer bound Σ_{j≤b}binom(n,j). Consequently a uniform positive support exponent is equivalent to a uniform power saving in N(1/2)/p. With order cutoff ordₚ(x)≥√(p/log₂ p) and the density-zero exceptional-prime quantifier, this is equivalent to Lehmer's conjecture by the [published prime-field formulation](https://arxiv.org/pdf/1810.13363) and the [order and converse argument](detecting-binary-growth-by-a-fixed-sign-sequence-on-one-multiplicative-orbit.md#an-explicit-sign-sequence-for-the-qualitative-lehmer-criterion). The power saving in this deterministic eigenvalue count remains unproved.

## Counts in individual bands of width 2/n

Fix 0<u₀<u₁<1. There are positive constants δ,c,C depending only on κ,u₀,u₁ for which every mark with b≤δn satisfies, on every interval I above and simultaneously for all u∈[u₀,u₁],

    exp(−C b) ≤ Pr_I{u≤λ(a xˢ)≤u+2/n} ≤ C exp(−c b).                    (3)

Only nontrivial graph frequencies occur in this count. The width 2/n is the deterministic one-step bound on the change of the eigenvalue along the orbit. Multiplying a frequency by x drops one cosine and adds one cosine.

Choose m=exp(−C₀ b) with C₀ sufficiently large in terms of u₀. On every interval of length ≥p^κ, the fraction starting at λ≤u₀/2 is at least m by the translated kernel estimate, provided δ is sufficiently small. Use the incomplete sum estimate with exponent κ/2 throughout this proof. Put τ=1−u₁ and K=⌈8/(τ²m)⌉. Decrease δ so that K≤p^(κ/2), K+n<ordₚ(x), and the Fourier bias Δ on intervals of length ≥p^κ satisfies Δ≤τ²m/8 at large primes. Remove the last K indices of I to obtain I′, which still has length ≥p^κ.

On the full additive frequency group consider the complex average of all characters indexed by x^(i+j) for 0≤i<K and 0≤j<n, with weights 1/(Kn). Combining equal exponents gives distinct characters with coefficients of sum one, each ≤1/K. By orthogonality its mean square is at most 1/K. Its squared absolute value has Fourier coefficient one-norm at most one, so its mean on the orbit starting in I′ is at most 1/K+Δ. If the next K values of λ all stay below u₁ then the real part of this average exceeds τ. Markov bounds the fraction of such starts by (1/K+Δ)/τ²≤m/4.

Consequently at least 3m/4 of the starts in I′, as a fraction of I′, begin at λ≤u₀/2 and reach λ≥u₁ within K samples. For every chosen u in the stated range, the first crossing gives one index in I with λ in [u,u+2/n]. Each crossing index accounts for at most K starts. This gives a fraction ≥3m/(8K) in I, proving the lower bound. The upper bound follows from the exponential moment proof of (2) using 1−u−2/n≥τ/2 for large p.

The proof also gives a lower bound at levels u that shrink with the prime. For every fixed u₁<1 and 0<u≤u₁ with b ln(2/u)≤c n, the same band [u,u+2/n] has fraction at least exp(−C b ln(2/u)), where the constants depend only on κ,u₁. Indeed start at λ≤u/2 with fraction m=exp(−C₀ b ln(2/u)) by the kernel estimate. The restriction on b ln(2/u) ensures that K=⌈8/((1−u₁)²m)⌉ still fits, that the orbit bias is absorbed, and that the squared-average argument applies unchanged. This reaches levels exponentially small in n/b when b/n tends to zero.

In particular fix u=1/2, take the first ⌈2p^{1/4}⌉ exponents of the orbit through 1, and count only eigenvalues in [1/2,1/2+2/n]. At marks of order ≥√(p/log₂ p) the following is equivalent to Lehmer's conjecture. Outside a density-zero set of primes, this fraction is at most p^(−ε) for every such mark, for some fixed ε>0. A positive rank fraction always gives the required upper bound by the exponential moment estimate on I. Conversely a power saving in this single band, by (3), forces b/n to be bounded below uniformly, also allowing the marks b>δn. The finite-prime equivalence above then applies.

The same equivalence holds if one counts only strict upcrossings, i.e. indices s with λ(a xˢ)<u≤λ(a x^(s+1)). The first crossing in the lower-bound proof begins strictly below u and both indices lie in I. Conversely every such crossing ends in [u,u+2/n], giving the upper bound on the shifted interval. One may omit the final index as a possible start if both samples must belong to I.

If U_I(u) is their fraction, allowing the following sample outside I, integration over the level gives

    ∫ U_I(u) du = n⁻¹ E_I[(cos(2πa xˢ/p)−cos(2πa x^(s+n)/p))₊] ≍ 1/n.

The equality integrates the interval crossed by each increment. For large p the two characters are distinct even up to sign since the order exceeds 2n. Their cosine difference has full-group mean zero, full-group second moment one, and absolute value at most two. The interval means of its first and second powers differ by O(Δ) by their bounded Fourier coefficient one-norms. Its interval mean positive part is therefore bounded above and below by absolute positive constants. For A≥2 the integral over |u−1|≥A/√n is at most C/(nA²). The full-group second moment of 1−λ is 1/(2n) by the same orthogonality and its orbit second moment adds O(Δ). A contributing start is within 2/n of such a level and an individual increment has length at most 2/n. Chebyshev gives the bound. Thus the integral over all levels has a universal order even though the individual level at 1/2 detects the small-rank marks.

Unconditionally the [all-prime logarithmic-width rank estimate](../../solved-conjectures/research/lehmer-mahler-measure/three-fixed-block-constructions-for-every-prime-cycle.md#an-unconditional-product-at-logarithmic-width) gives b≥c n(ln ln n/ln n)³ at these orders. Thus the fraction in the specified band, or the fraction of strict upcrossings there, is at most exp(−c n(ln ln n/ln n)³) at every sufficiently large eligible prime. The coefficient of n in this exponent still tends to zero. A [separate bound closer to the spectral mean](where-every-long-orbit-interval-meets-the-power-cayley-spectrum.md) gives occupied bands at every rank and exhibits orbit intervals missing a prescribed lower part of the spectrum.
