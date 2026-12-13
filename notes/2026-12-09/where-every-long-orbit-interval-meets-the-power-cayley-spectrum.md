# Where every long orbit interval meets the power Cayley spectrum

Let p be a sufficiently large prime, n=⌈log₂p⌉, and x∈𝔽ₚ^×. Let b be the largest number of its first n powers on which all binary subset sums are distinct. Normalize the eigenvalues and the real exponential sum by

    λ(l)=1−S(l),       S(l)=n⁻¹ Σ_{j<n} cos(2π l x^j/p).

Fix 0<κ<1/2, a≠0, and an interval I of consecutive exponents with 2p^κ≤|I|≤ordₚ(x). Let 0<γ≤κ/4 be an incomplete geometric-sum exponent such that on every consecutive interval of length ≥p^κ and at most ordₚ(x), each nonconstant additive character averaged on a x^s has modulus ≤p^(−γ). Such a γ depends only on κ; use Bourgain's theorem with exponent κ/2 and reduce the resulting saving to absorb constants. Use a sufficiently small absolute c>0 and put v=c√[γ/ln(2/γ)]. Then

    Pr_I{λ(a x^s)≤1−2v} ≥ max{exp(−C b), p^(−γ/8)},                     (1)
    exp(−Cκ b) ≤ Pr_I{u≤λ(a x^s)≤u+2/n} ≤ Cκ exp(−cκ b)                (2)

simultaneously for all u∈[1−v,1−v/2]. The C in (1) is absolute. In particular (2) counts individual narrow spectral bands at every rank. The original fixed-cutoff argument proves the band estimate throughout any fixed compact subinterval of (0,1) when b/n is sufficiently small. [Fixed-cutoff count and first-crossing argument](counting-power-cayley-eigenvalues-at-a-fixed-cutoff.md) · [Bourgain, Theorem 3.2](https://www.numdam.org/item/10.1016/j.crma.2004.06.013.pdf#page=5)

## A positive real part on each interval

The following argument for (1) also works on every I of length at least p^κ. In normalized counting measure on all additive frequencies, all Fourier coefficients of S are nonnegative and sum to one. This remains true of every positive integral power of S. Write 𝔼₀ for this full mean. For 1≤k≤n/4,

    𝔼₀ S^(2k) ≥ n^(−2k) binom(n,k) (2k)!/4^k ≥ (k/(e² n))^k,
    𝔼₀ S^(2k+1) ≥ 0.                                                     (3)

Indeed the ordered multiplications in which each of k distinct sites occurs twice contribute (2k)!/2^k per k-set. The Fourier constant of their product of cosines squared is at least 2^(−k), by taking a zero mode from each factor. Every other contribution is nonnegative. The last inequality uses binom(n,k)≥(n/k)^k and (2k)!≥(2k/e)^(2k).

Take η=c₁γ/ln(2/γ) with sufficiently small absolute c₁, and k=⌊η n⌋. For all sufficiently large p depending on κ, k≥η n/2. Set B=(k/(e²n))^k. Choose c₁ small enough that (2k+1)ln(100e²n/k)≤(γ/16)ln p; this is possible uniformly in γ because η ln(1/η)≤C c₁(1+ln(1/c₁))γ and n∼ln p/ln 2. Fourier coefficient one-norm one makes the error in either moment of (3) on I at most p^(−γ). With S_+=max(S,0),

    2 𝔼_I S_+^(2k+1)
      = 𝔼_I |S|^(2k+1) + 𝔼_I S^(2k+1)
      ≥ (B−p^(−γ))^(1+1/(2k)) − p^(−γ)
      ≥ B^(1+1/(2k))/8.

Write M=B^(1+1/(2k))/16, so 𝔼_I S_+^(2k+1)≥M and M/2≥p^(−γ/8) at large p. Since S_+≤1 the fraction with S_+≥(M/2)^(1/(2k+1)) is at least M/2. This last threshold is at least c₂√η, with c₂ absolute. Taking 2v≤c₂√η gives the prime-power term in (1).

For the rank term the autocorrelation of a half-radius spectral ball gives Pr_I{λ≤1/2}≥exp(−C₀ b)−p^(−γ) with absolute C₀, as proved in the fixed-cutoff note. Take v≤1/4. When C₀ b≤(γ/2)ln p the preceding ball estimate gives ≥exp(−C b). Otherwise p^(−γ/8) itself is ≥exp(−C b). This proves (1).

## Passing through a prescribed band

Put m=max{exp(−C b),p^(−γ/8)} from (1), and K=⌈32/(v² m)⌉. For sufficiently large p, K≤p^(γ/7), K+n<ordₚ(x), and p^(−γ)≤v²m/32. Drop the last K indices to obtain I′, retaining at least half of I and at least p^κ indices. For starts in I′ average the complex characters of x^(i+j) over 0≤i<K and 0≤j<n, with common frequency a x^s. Equal exponents can be combined before averaging over s; their distinct frequencies have weights summing to one and individually at most 1/K. Thus the mean squared modulus over the full additive frequency group is at most 1/K. The squared-modulus Fourier coefficient one-norm is at most one, so its I′-mean is at most 1/K+p^(−γ).

If the next K samples all have λ<1−v/2, the real part of this complex average exceeds v/2. By Markov this happens for at most m/4 of all starts in I′. By (1), at least m of the starts have λ≤1−2v. Hence a fraction ≥3m/4 start there and reach λ≥1−v/2 in these K samples. Multiplication by x changes λ by at most 2/n because a single cosine leaves and another enters. For each prescribed u∈[1−v,1−v/2] the first crossing gives an index in the band [u,u+2/n], with at most K possible initial starts per index. The fraction in I is at least 3m/(8K)≥c v²m². This is ≥exp(−Cκ b), as b≥1. The upper bound follows by the interval moment estimate for S, since S≥v/2−2/n≥v/4 on the chosen band at large p. [Interval moment estimate (6) with no conditioning](counting-correlated-shifts-of-one-sign-sequence-on-prime-orbits.md#multiplying-the-counts-for-tests-at-the-same-shift)

## Intervals that miss a deeper cutoff at primitive multipliers

There are absolute c₃,C₃>0 with the following property. Fix 0<λ₀<1. At every sufficiently large prime there is a primitive x and an interval of consecutive starts of length at least c₃ p^[c₃(1−λ₀)²] on its single nonzero orbit for which every eigenvalue is >λ₀. Consequently a cutoff λκ with a positive lower count on every admissible interval at every sufficiently large prime must satisfy 1−λκ≤C₃√κ.

To see this, set m₀=⌊n/4⌋. There are at most m₀3^{m₀} elements of the prime field satisfying some nonzero polynomial of degree <m₀ with coefficients −1,0,1. This is o(√p). The multiplicative group has φ(p−1)≥√((p−1)/2) generators: for a prime power l^a, φ(l^a)≥√(l^a) except at l^a=2, where the ratio is 1/√2. Thus at least one primitive multiplier has its first m₀ powers dissociated. For this multiplier the full-frequency upper bound Pr₀{λ≤λ₀}≤C exp(−c(1−λ₀)²b) from the fixed-cutoff note is at most C p^[−c₄(1−λ₀)²]. The same upper bound, with a larger absolute C, holds on the full nonzero orbit, which contains every nonzero field frequency exactly once. The expected number of hits on a length-L interval with uniform initial exponent is bounded by LC p^[−c₄(1−λ₀)²]. Taking L=⌊p^[c₄(1−λ₀)²]/(2C)⌋ produces an interval with no hit. This gives the claimed obstruction, including for a=1. The sufficient range in (1) involves the incomplete-sum saving γ(κ), while this limitation involves the physical interval exponent κ itself.

## Sampling labelled steps at a shrinking cutoff

For every 0<z<1 the full counting law satisfies

    Pr₀{λ(l)≤z} ≥ exp[−8b ln(2/z)].                                       (4)

On every tested orbit interval and for every target l₀∈𝔽ₚ the same lower bound holds for Pr_I{λ(a x^s−l₀)≤z} after subtracting p^(−γ). It remains effective down to exponentially small cutoffs in n/b when b/n is small.

To prove this choose M sites independently, uniformly and with replacement from [0,n). In each sampled list, a dissociated mask contains at most b positions: no two copies of an original position can both belong, and the remaining indices must be dissociated in the original list. Hence the number of distinct binary subset sums of that list is at most Σ_{i≤b} binom(M,i)≤(eM/b)^b for M≥2b by binary Sauer. Conditional on the list, fair binary sums therefore have collision probability at least (b/(eM))^b. By Fourier inversion this collision probability is the full mean of the product of the M factors cos²(π l x^j/p). Averaging over the sampled sites makes the product exactly

    G(l)=(1−λ(l)/2)^M

at each frequency. Thus 𝔼₀ G≥(b/(eM))^b. Put h=ln(2/z) and M=⌈32bh/z⌉. Then ln(eM/b)≤7h and Mz/2≥16bh. Outside λ≤z one has G≤exp(−16bh). As G≤1, the desired probability is at least exp(−7bh)−exp(−16bh)≥exp(−8bh), proving (4). The Fourier coefficients of G are nonnegative and sum to G(0)=1, and translation preserves their absolute sum. The orbit mean of G(a x^s−l₀) is consequently at least 𝔼₀G−p^(−γ); the same off-ball bound gives the translated claim. The full-frequency argument uses only finite abelian group orthogonality and the binary rank of the labelled generators.
