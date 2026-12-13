# Detecting binary growth by a fixed sign sequence on one multiplicative orbit

At an odd prime p set n=ceil(log₂ p). For x≠0 write Sₙ for the set of subset sums of its first n powers, b for the maximum number of sites with all subset sums distinct, and E for minus the logarithm of the collision probability of two independent fair binary words. Put eₚ(v)=exp(2πiv/p) and fix 0<κ<1/2.

For arbitrary complex coefficients zⱼ, every a≠0 and every interval I of consecutive exponents with p^κ < |I| ≤ ordₚ(x), one has at all sufficiently large p

    max over s in I of |Σⱼ zⱼ eₚ(a x^(s+j))| ≥ cκ [β/ln(2/β)] Σⱼ |zⱼ|,    β=b/n.     (1)

There exists a single infinite sequence of signs σ and an absolute C such that simultaneously at all sufficiently large p and all x with order >√p,

    max over l in Fₚ of |Σⱼ σⱼ eₚ(l xʲ)| ≤ C √(n(E+ln(2n))).                      (2)

Almost every independent fair sign sequence satisfies (2). Thus a lower bound cn for this sequence on the required primes would imply E≥c′n, hence |Sₙ|≥exp(c′n). In the other direction, ln|Sₙ|≥cn implies b≥c″n by the binary Sauer bound and (1) then applies to every sign sequence.

## Extracting correlation from subset sums

Take a maximum dissociated set D₀. Over the 2n−1 translates with offsets from −n+1 to n−1, its clipped translates count each site exactly b times. Some dissociated D captures at least the fraction δ=b/(2n−1) of Σ|zⱼ|. Assume the total weight is nonzero. No two first-n powers coincide up to sign because ordₚ(x)>2n for these lengths.

Use normalized counting measure on additive frequencies l. For |t|≤1 form the nonnegative product Rₜ(l)=∏[1+t Re(uⱼ eₚ(l xʲ))] over j in D with |uⱼ|=1. Its mean is one by dissociation. At any fixed frequency the sum of the absolute weights of all expansion terms at t=1 is at most one. These weights add to a Fourier coefficient of the unphased product, a nonnegative function of mean one. At frequency −xʲ the coefficient of t vanishes outside D and equals the conjugate of uⱼ divided by two on D.

On polynomials of degree at most m, differentiation at zero is represented by a real signed measure ν on [−r,r] of variation ≤m/r for 0<r≤1/2. Bernstein's inequality at the center gives this norm bound, followed by Hahn–Banach extension and the representation theorem for functionals on continuous functions. Integrating Rₜ against ν removes its constant and all degrees from 2 through m and retains its linear coefficient. Higher degrees contribute at most m r^m at any frequency. Choose uⱼ=zⱼ/|zⱼ| on nonzero weights. The real part of the full average paired with Σ zⱼ eₚ(l xʲ) is at least (δ/2−m r^m)Σ|zⱼ|.

Over the interval I each nonzero additive Fourier mode evaluated at l=a xˢ has mean of modulus at most p^(−γ), where γ=γ(κ)>0, by Bourgain's estimate for incomplete geometric progressions. Translating I is absorbed in a. The sum of the absolute Fourier coefficients of Rₜ is at most (1+r)^b. Replacing the full average by the I-average in the paired expression costs at most (m/r)p^(−γ)(1+r)^b Σ|zⱼ|. Its absolute value is at most (m/r)[1+p^(−γ)(1+r)^b] times the maximum in (1), since Rₜ is nonnegative with full mean one. Choose r depending only on κ so that (1+r)^n ≤ p^(γ/2) eventually. Take m=ceil(C ln(2/δ)) with sufficiently large C. Then m r^m≤δ/8 and the orbit error is o(δ), even at δ=1/(2n−1). This proves (1). The incomplete exponential sum estimate is Bourgain's. [Sum-Product Theorems and Applications, §6, Theorem 1](https://beckassets.blob.core.windows.net/product/readingsample/147474/9780387370293_excerpt_001.pdf#page=18)

## One sequence for all slow prime words

For a list of n elements in a finitely generated torsion-free abelian group, map each character into the n-torus of its phases in turns. Give the image Haar probability and its unnormalized Euclidean torus metric. If the negative log binary collision probability is B, Fourier inversion gives mean exp(−B) for the product of cos²(πθⱼ). The product is at most exp(−c Σ‖θⱼ‖²), so the ball of radius C√(B+1) has measure at least exp(−B)/2. A maximal separated set covers the image at twice this radius with at most 2 exp(B) centers.

At fixed n divide the marks into dyadic bins with E≤B≤2E+1. For E≥cn the trivial bound n suffices. Otherwise the full-word lift supplies a marked nontorsion unit α whose native collision exponent is at most 2E. Each modular phase point occurs in its native torus by composition with reduction. There are at most exp(CB) possible native minimal polynomials for this bin over all primes of length n. The prefix of length s=ceil(4B)+2 has native collision probability at least exp(−2B)>2^(−s). Thus a nonzero signed polynomial of degree <s vanishes at α. There are fewer than 3^s possibilities, each with at most s irreducible factors. Shrinking c ensures s≤n. [Full-word prime lift](../../solved-conjectures/research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md)

Use the nets for this catalogue, retaining only native sources of collision exponent at most 2B. Independent fair signs give a complex Rademacher sum with tail at most 4 exp(−c u²/n) at every center. The error away from a center is at most 2π√n times the torus distance. A union bound gives probability at most n⁻⁴ of exceeding C√(n(B+ln(2n))) at any eligible character in this bin. Summing over bins and n proves (2) by Borel–Cantelli.

## Every frequency is approximated on every long orbit interval

For l₀ in the prime field define d(l,l₀)²=Σⱼ‖(l−l₀)xʲ/p‖², with distances to the nearest integer. Let γ=γ(κ) be an exponent in the incomplete sum estimate. For an integer q≥1 write Y for the support size with digits 0,…,q on the original n sites. Provided Y p^(−γ) ≤ 1/4, at least a fraction 1/(4Y) of the shifts s∈I satisfy

    d(a xˢ,l₀)² ≤ C ln(2Y)/q.                                           (3)

This works for every target l₀, uniformly over a and the position of I. The additive Fourier transform of G(l)=∏ⱼ cos^(2q)(π l xʲ/p) has nonnegative coefficients adding to one: G is the characteristic function of a sum of differences of fair bits stacked q times. Its full mean is the collision probability of two q-fold stacks, at least 1/Y. Translation by l₀ preserves the Fourier coefficient one-norm. The mean of G(a xˢ−l₀) on I is therefore at least 1/Y−p^(−γ). As G≤1, the fraction on which G≥1/(2Y) is at least 1/(4Y). The Gaussian upper bound on cos² proves (3) there.

For b/n sufficiently small depending only on κ, the wider-digit box estimate and the binary Sauer bound give ln Y ≤ b ln(en/b)+b ln q. Take q=floor(exp(cκ n/b)), with cκ sufficiently small. Then ln Y≤(γ/2)ln p, and (3) gives

    min over s in I of d(a xˢ,l₀)/√n ≤ Cκ exp(−c′κ n/b).                (4)

If one frequency is at normalized distance at least ε from every shift on one such interval, then b≥cκ n/ln(Cκ/ε) and the binary support has at least 2^b elements. Enlarging Cκ covers the case where b/n was already bounded below. [Digit-box growth estimate (1)](../../solved-conjectures/research/lehmer-mahler-measure/how-the-dissociated-rank-changes-with-the-digit-width.md)

For any coefficients, replacing a maximizing full frequency by its approximant changes the sum by at most 2π‖z‖₂ √n Cκ exp(−c′κ n/b). Thus on any sequence with b/n→0, each such interval samples the full maximum to exponentially small error in n/b after normalization by √n‖z‖₂.

## A quantitative test on each high-order orbit

A stronger simultaneous sign theorem gives one infinite sequence σ for which the full-frequency maximum lies between c√(nb) and C√(nb) at every sufficiently large prime and x of order >√p. For b/n small enough depending on κ, (4) reduces the lower bound by at most half, since exp(−c′κ/β)=o(√β). For larger b/n the all-sign lower bound (1) absorbs a κ-dependent constant. Hence for these same signs

    cκ √(nb) ≤ max over s in I of |Σⱼ σⱼ eₚ(a x^(s+j))| ≤ C√(nb)          (5)

for every allowed interval and every coset a. Almost every fair sign sequence has this property. [Random Fourier norm and prime sampling](one-sign-sequence-measures-dissociation-on-every-original-prime-word.md)

## An explicit sign sequence for the qualitative Lehmer criterion

Concatenate the binary representations of the positive integers in order, beginning 1|10|11|100|101, and replace 0 by −1 and 1 by +1 to form σ. Put T=ceil(p^(1/4)) and

    A(p,x)=n⁻¹ max over 0≤s<T of |Σⱼ₌₀,…,ₙ₋₁ σⱼ eₚ(x^(s+j))|.

Lehmer's conjecture is equivalent to the existence of c>0 such that the following set of primes has relative density zero:

    {p : some x of order ≥ √(p/log₂ p) satisfies A(p,x)<c}.                (6)

The equivalence uses precisely the explicit signs just defined. The quantitative bounds (2) and (5) for individual moving sources were proved for almost every sequence.

If Lehmer holds, Theorem 4(c) of Breuillard and Varjú gives a fixed δ>0 outside an exceptional set of density zero such that every multiplier of the indicated order has |Sₙ|>p^δ. The test at all degrees d≤log₂ p reduces to the largest integer degree by nesting, and the order cutoff for δ-bad primes is below the order in (6). The binary Sauer bound implies b≥cδ n, with a constant depending on δ. Equation (1) with κ=1/5 now gives (6). [Finite-prime theorem, pp. 2–4](https://arxiv.org/pdf/1810.13363#page=2)

For the converse fix a nontorsion algebraic unit α with logarithmic Mahler measure H. For a word v of m signs put Zα(v)=supχ |Σ vⱼ χ(αʲ)| on characters of its additive order, with characters written on the unit circle. For every normal binary sign sequence the bound

    limsup as n→∞ of Zα(σ on the first n sites)/n ≤ C√H                  (7)

holds with absolute C. Average the absolute block bounds over all consecutive m-site windows. A shifted character is still a character on the original powers by composition with multiplication by α. Each interior site occurs m times, and the two ends incur total error O(m²) before division by m. Normality bounds the left side by E_signs Zα(v)/m for each fixed m. The ball covering proof above, averaged using the Rademacher tail for the finitely many centers, bounds this quantity by C√((Eα(m)+1)/m). The native collision exponent satisfies Eα(m)≤ln|Sₘ(α)|≤mH+Oα(ln(2m)). Indeed pack the box of conjugate values in boxes of diameter less than one per embedding; distinct values cannot share such a box by the integral norm. Let m tend to infinity.

The integer-concatenation sequence is normal. For fixed block length m and tolerance ε, all but o(2ˡ) length-l binary strings have frequency of each fixed m-word within ε of 2^(−m), by bounded differences on independent random digits. The exceptional count remains o(2ˡ) on fixing the leading bit at one. Its total contribution is negligible even partway through the length-l list, because the preceding list alone has order l2ˡ bits. Occurrences crossing concatenation boundaries have density tending to zero.

If Lehmer fails, choose a fixed α with H so small that the right side of (7) is less than any proposed c. A positive-density set of primes splits in its Galois closure. Deleting a density-zero set ensures the reduced order is at least √(p/log₂ p), by Lemma 6 of the published paper. Each additive character at a reduction x comes from a native character. Thus A(p,x)<c at all sufficiently large primes in this positive-density set. This proves (6). The uniform lower bound in (6) remains open.

## Estimating rank on the original list

For a fixed input no algebraic lift or universal sequence is needed for this algorithm. Draw n independent signs, compute the incomplete-orbit maximum in (5), square it and divide by n. The mean comparison for the full maximum and the bounded-differences inequality give a constant-factor estimate of b with probability at least 1−2 exp(−c b). For small β, (4) preserves at least half the full maximum on this event. For β bounded below, (1) gives the lower bound deterministically and the trivial upper bound n suffices. The approximation constants on the sampled interval may depend on κ. For fixed 0<κ<1/2 and order >√p one can evaluate the maximum on ceil(2p^κ) shifts using O(n p^κ) complex phase operations and modular multiplications. Computing every phase with absolute error at most 1/n changes the unnormalized maximum by at most one. The output estimates the size of a largest dissociated set.

For arbitrary complex weights the ratio of the orbit and full suprema tends to one uniformly when β→0. Put vⱼ=|zⱼ|/Σ|zᵢ| and use qⱼ=1+ceil(Q n vⱼ) fair-bit stacks at site j, with Q=floor(exp(cκ/β)). The anisotropic box bound gives a joint log support of at most ln|Sₙ| plus the maximum of Σ ln qⱼ over dissociated subsets. By concavity this maximum is at most b ln(2+Qn/b). The total is below (γ/2)ln p for small enough cκ and β. The proof of (3) gives a shift s with Σ vⱼ‖(a xˢ−l₀)xʲ/p‖² ≤ C ln(2Y)/(Qn) ≤ Cκ/Q. Weighted Cauchy–Schwarz bounds the error by Cκ Q^(−1/2)Σ|zⱼ|. The full-frequency bound in (1) absorbs this error relative to its value, uniformly over all nonzero coefficient vectors. [Anisotropic digit-box comparison (2)](../../solved-conjectures/research/lehmer-mahler-measure/how-the-dissociated-rank-changes-with-the-digit-width.md)
