# How many shifts of one sign sequence correlate on a prime orbit?

Let p be prime, n=⌈log₂ p⌉, and take a nonzero multiplier x modulo p. Write b for the largest number of sites in 1,x,…,xⁿ⁻¹ with distinct binary subset sums. Fix 0<κ<1/2. For a nonzero a and an interval I of consecutive exponents of length between 2p^κ and the order, give I uniform probability. For a sequence of signs put

    F(s) = Σ_{0≤j<n} σⱼ exp(2πi a x^(s+j)/p).

For almost every infinite sequence of independent fair signs, simultaneously at every sufficiently large p, every eligible x,a,I, and every real q≥2, one has

    cκ √(n min(q,b)) ≤ ‖F‖_{L^q(I)} ≤ Cκ √(n min(q,b)).                  (1)

The sequence can be the same for every κ. For kκ≤k≤b, the fraction of starts in I with |F(s)|≥uκ√(nk) lies between exp(−Cκ k) and exp(−cκ k), for positive constants depending only on κ. When b/n stays bounded below the moment bounds hold for every signing, with constants also depending on that lower bound. A uniform positive lower bound on b/n outside a density-zero set of primes remains open.

## Moment growth before reduction

Use the compact dual of the additive group of a nontorsion algebraic unit, or the full additive dual of the prime field. Write χⱼ for the character indexed by the j-th power and B for the largest dissociated mask in the list. For any coefficient vector v and q≥2,

    ‖Σ vⱼχⱼ‖_q ≤ C √(qn/B) ‖v‖₂.                                       (2)

On a dissociated mask D the right side is C√q ‖v_D‖₂. Indeed for |y|≤1 and t≥0, exp(ty)≤exp(Ct²)(1+s y) with s=t/(1+t). For t≤1 use the logarithm's Taylor expansion at zero on |s y|≤1/2, and for t≥1 use exp(t)(1+t)≤exp(2t²). Apply this to the rotated real part of each character, taking t proportional to the coefficient modulus. The product of its linear factors integrates to one by dissociation. The resulting Gaussian tail yields the claimed real and imaginary moment bounds. All 2n−1 translates of a maximum mask, clipped to the n sites, remain dissociated and cover each site B times. Minkowski followed by Cauchy–Schwarz gives (2).

For independent signs let Y_q=‖Σσⱼχⱼ‖_q. This is convex in the real coefficients with Euclidean Lipschitz constant L≤C√(qn/B). Around its median m_q, Talagrand's inequality gives a deviation bound C exp(−c t²/L²), hence ‖Y_q−m_q‖_{L^q(signs)}≤C L√q. [Talagrand’s median inequality, Corollary 9.5.8](https://ocw.mit.edu/courses/18-226-probabilistic-methods-in-combinatorics-fall-2022/mit18_226_f22_lec_full.pdf#page=161)

For even 2≤q≤n/2, (E_signs Y_q^q)^(1/q) lies between c√(nq) and C√(nq). The upper bound follows from the Rademacher estimate at each character. For the lower bound, either the real or the imaginary components have modulus ≥1/√2 on ≥n/2 sites. In the 2k-th moment of that real Rademacher sum retain terms formed by k distinct pairs, each site used twice. Every surviving term is nonnegative. For k≤n/4 the retained contribution is at least (cnk)^k. Integrate over characters. Therefore for q≤c₀B with sufficiently small absolute c₀, the error CL√q is at most half the lower bound. The median is comparable to √(nq), and

    Pr_signs{Y_q outside [c√(nq),C√(nq)]} ≤ C exp(−c′ B).               (3)

The exponent is B even for small q. Monotonicity fills in intermediate real indices, and the last even moment at q comparable to B bounds all larger moments below. The random supremum upper bound C√(nB) fails with probability at most C exp(−c B) by the mean estimate and bounded differences in the [supremum proof](one-sign-sequence-measures-dissociation-on-every-original-prime-word.md). The union over all needed moments costs at most a factor n.

## Comparing every moment on the prime and its algebraic source

For b≤δn the [source theorem and lattice covering estimate](one-sign-sequence-measures-dissociation-on-every-original-prime-word.md#how-accurately-prime-characters-sample-a-native-source) give a nontorsion unit α with native rank b≤B≤3b. Every native phase vector is within Euclidean torus distance C exp(−c n/b)√b of a modular one. Modular phase vectors form a subgroup of the native torus image by reduction. Draw Z from native Haar probability, choose a nearest modular vector r(Z), and add an independent uniform modular vector U to both. Then V=r(Z)+U is uniform modular and independent of D=Z−r(Z). The vector V+D=Z+U is native Haar. This couples the two laws with the displacement bound holding surely.

Conditional on D, the difference between the two signed sums is a polynomial on V with coefficients σⱼ(exp(2πiDⱼ)−1). By (2), its L^q norm, also after averaging over D, is at most C exp(−c n/b)√(nq). Cauchy–Schwarz gives the alternative uniform bound C exp(−c n/b)√(nb). Hence the absolute difference of the modular and native q-norms is bounded by

    C exp(−c n/b) √(n min(q,b)).                                        (4)

This controls the small moments even in arbitrarily large degrees at fixed small b/n.

In each dyadic rank bin b in [B₀/2,B₀] the catalogue has size at most exp(C(1+B₀²/n)) across all primes of the same width. By (3) the probability of failure for one of the needed native moments or suprema at this width and bin is at most Cn exp(C(1+B₀²/n)−c B₀). The interval hypothesis implies order ≥2p^κ, hence all n powers are distinct. The [distinct-power support bound](counting-subset-sums-by-the-number-of-sites-and-distinct-residues.md) and binary Sauer give b≥c√n. The [rank-sensitive lattice and catalogue](../../solved-conjectures/research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md) used in (4) require only order exceeding (log₂ p)², also automatic here. Choose δ sufficiently small. The probabilities are summable over bins and n. Borel–Cantelli and (4) prove (1) on the full prime group for all b≤δn. We can shrink δ further depending on κ.

## Sampling the moments on every orbit interval

Write G(ℓ)=Σσⱼ exp(2πiℓxʲ/p). For even index 2k the additive Fourier coefficient one-norm of |G/n|^{2k} is at most one. Each nonconstant additive character has average of modulus at most p^(−γ) along the tested orbit interval for some γ=γ(κ)>0 at sufficiently large p. The full and interval means of |G/n|^{2k} therefore differ by at most p^(−γ), at every k. [Bourgain, Theorem 3.2](https://www.numdam.org/item/10.1016/j.crma.2004.06.013.pdf#page=5)

In the small-rank range, for 1≤k≤b the full mean is at least (c k/n)^k. For those k, k ln(n/(ck))≤b ln(Cn/b) with δ sufficiently small. Shrink δ in terms of γ until this is at most (γ/2)ln p. The interval mean is then within a factor of two of the full mean in the entire range. For larger moments use monotonicity and the uniform full-group supremum.

For b≥δn, the deterministic supremum inequality in the [orbit interpolation proof](detecting-binary-growth-by-a-fixed-sign-sequence-on-one-multiplicative-orbit.md#extracting-correlation-from-subset-sums) gives Σ|vⱼ|≤Kδ ‖Σvⱼχⱼ‖∞ on the full group: use its full-group Riesz product argument, which requires only order greater than 2n. Equivalently, use its interval interpolation argument with exponent κ/2. For every sign multiplier εⱼ, the functional Σvⱼχⱼ ↦ Σ εⱼvⱼ has norm at most Kδ. Extending it to all functions on the group gives a measure of total variation at most Kδ with these Fourier multipliers (reverse the argument if needed). Convolution gives

    ‖Σ εⱼσⱼχⱼ‖_{2k} ≤ Kδ ‖Σ σⱼχⱼ‖_{2k}.

Average the 2k-th powers over ε. The paired-term argument gives a lower bound cδ√(nk) for the full 2k-norm at 1≤k≤n/4, for every σ. Equation (2) gives the upper bound Cδ√(nk). Transfer the even moments up to k=ηn with η>0 small enough in terms of δ and γ, as above. For larger moments the lower bound at ⌊ηn⌋ and the trivial upper bound n suffice, since b≥δn. Monotonicity fills in the real indices. Intersecting the probability-one events for countably many κ decreasing to zero covers every allowable κ.

Finally apply Paley–Zygmund to |F|^{2k} using (1) at 2k and 4k. For k≤b this gives probability at least exp(−Cκ k) at some fixed threshold uκ√(nk). At that same threshold, Markov's inequality and (1) at an even index comparable to εk, with ε sufficiently small depending on uκ,Cκ, give the upper probability bound for k≥kκ. The range of this two-sided count is determined by the number of independent original sites.

## Multiplying the counts for tests at the same shift

Fix one eligible p,x,a,I and draw independent rows of n fair signs. Write Fᵢ(s) for the sum in row i. There are constants u,c,C>0 depending only on κ with the following properties. Require the same s to satisfy |Fᵢ(s)|≥u√(ni) for every i=1,…,t. If t≤c√b, then except with probability at most Ct exp(−c b/t) over the signs, the fraction of such shifts lies in

    [exp(−C t(t+1)/2), exp(−c t(t+1)/2)].                               (5)

If t≥C√b, the probability over the signs of even one such shift anywhere in the full additive frequency group is at most C exp(−c t²). Thus the number of successive tests one shift can pass lies between constant multiples of √b with probability tending to one as b grows. Here the random experiment is for the given input. The simultaneous assertion over all inputs in (1) concerns a single row.

First transfer (2) to I. For an even r, the orbit error in the r-th moment of Σvⱼχⱼ is at most p^(−γ)(√n ‖v‖₂)^r by Fourier expansion. For r≤ηb with η sufficiently small in terms of γ, p^(−γ)(b/r)^(r/2)≤1 since b≤n and n≈ln p/ln 2. For r≥ηb use the trivial supremum √n‖v‖₂. With monotonicity this gives (2) on I, with a κ-dependent constant. If A⊂I has relative size exp(−h), its conditional measure ν satisfies

    ‖Σ vⱼχⱼ‖_{L^q(ν)} ≤ Cκ √((q+h)n/b) ‖v‖₂,       q≥2.                 (6)

Indeed compare to the unconditional moment of order r=q+h by Hölder at cost exp(h/r)≤e.

For a fresh row let Y_q be its q-norm on ν. The paired-term annealed lower bound and Rademacher upper bound hold for every probability measure on phase vectors. By (6) the Euclidean Lipschitz constant is Cκ√((q+h)n/b). The median therefore differs from (E Y_q^q)^(1/q) by at most Cκ√(qn(q+h)/b). For q+h≤cκ b with cκ sufficiently small, convex concentration gives

    Pr{Y_q outside [c√(nq),C√(nq)]} ≤ C exp(−cκ bq/(q+h))

at even q in this range. Apply this at 2k,4k and an even index comparable to εk with ε a sufficiently small absolute constant. Paley–Zygmund and Markov give a conditional fraction between exp(−Ck) and exp(−ck) above a common threshold u₀√(nk). This holds for k≥k₀, 4k+h≤cκ b, with sign failure probability at most C exp(−cκ bk/(k+h)).

Start with A=I and take k=k₀i at step i, increasing the fixed integer k₀ if needed. On success keep the shifts above threshold. The negative log fraction retained up to step i−1 is at most Ck₀i(i−1)/2. Therefore the hypothesis holds through t≤c√b. The conditional failure probability at stage i is at most C exp(−c b/i). Adding these bounds and multiplying the conditional fractions proves (5), with u=u₀√k₀.

For the opposite bound let χ(ℓ) be the phase vector of a full additive frequency. A common matching point must have the Euclidean norm of its row sums at least u√(nt(t+1)/2). Bound that norm using a 1/2-net of the unit sphere of complex t-space of size at most 5^{2t}. For a fixed vector v of the net, the expected full supremum of |Σᵢⱼ vᵢ σᵢⱼ χⱼ(ℓ)| is at most C√(nb). Replacing the signs by standard real Gaussians costs an absolute factor by conditioning on their signs and applying Jensen to their magnitudes. Summing over i gives independent complex Gaussian coefficients across j. Their real and imaginary components separately have standard deviations at most one, so the [Gaussian supremum bound](one-sign-sequence-measures-dissociation-on-every-original-prime-word.md#the-mean-for-one-orbit) applies to each part. Bounded differences gives tail C exp(−c z²/n) above the mean since the squared single-entry sensitivities sum to 4n. For t≥C√b the required supremum for some net vector exceeds the mean by c t√n. The net size is absorbed in exp(−c t²).

There is also a uniform version using a median. Choose independent infinite copies of the sign array, and at width n take the first n copies. With probability one, at every sufficiently large prime and for every eligible x,a,I, a majority of the copies satisfy (5) simultaneously at all t≤c√b and have no matching frequency at any t≥C√b. Indeed the failure bound per copy, summed over the lower range and applied at the first upper index, is at most exp(−c′√b) for large b. Independence bounds the probability that at least half of n copies fail by 2ⁿ exp(−c′n√b/2). There are exp(O(n)) choices of p,x,a and of the two interval endpoints modulo the order. The lower bound b≥c√n therefore makes the total summable in n. The index at which the median loses its last common shift measures √b uniformly across the inputs.

Averaging the fraction over the sign arrays has a different behavior. At each fixed phase vector, the paired-term Rademacher lower bound, Paley–Zygmund and the scalar subgaussian upper bound give single-row success probability between exp(−Ci) and exp(−ci) at threshold u√(ni), for all sufficiently large i≤cᵤ n. The lower bound at the finitely many smaller indices follows from the same moment argument with a fixed larger even index. Independence across rows at this fixed point gives an expected joint fraction exp(−Θ(t²)) for 1≪t≤cᵤ n, for any collection of phase vectors. The typical count and its cutoff in (5) register how many of the original powers have distinct subset sums.
