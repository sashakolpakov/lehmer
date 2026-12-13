# Reading consecutive blocks through a polynomial relation

Let α≠0 have degree d and satisfy α^D A(α)=B(α), where D≥1, A,B are integer polynomials of degree at most a and A(α)≠0. Suppose β≠0 satisfies A(β)=0 and B(β)≠0. Write S_n(z) for the binary subset sums on the first n powers of z, and H_n(z) for their fair-word Shannon entropy in nats. For an integer k≥1 put w=min(D,d−(k−1)a) and require w≥1. Then

    |S_(kD)(α)| ≥ 2^w |S_w(β)|^(k−1),
    H_(kD)(α) ≥ w ln 2+(k−1)H_w(β).                                    (1)

The first line is the size of an injectively summed product of alphabets from k consecutive blocks of length D.

In block i, numbered from 0 to k−1, use the first w bits and write their polynomial as U_i. Multiplying the sum at α by A(α)^(k−1) gives the value of

    W = Σ_{i=0}^{k−1} A^(k−1−i) B^i U_i.

Its degree is at most w−1+(k−1)a<d, so the endpoint specifies W. Evaluation at β determines U_(k−1)(β). For i≥1 choose one binary representative per distinct value in S_w(β), and allow every binary polynomial in block zero. The last polynomial is then determined. Subtract B^(k−1)U_(k−1) and divide by A. Iteration recovers every chosen polynomial, proving the first line.

For independent fair U_i, write V=U_(k−1)(β). Since W determines V, H(W)=H(V)+H(W|V)≥H(V)+H(W|U_(k−1)). Given the last polynomial, the subtraction and division leave exactly the earlier independent polynomial. The single-block polynomial has entropy w ln 2. Iterate and add the omitted independent digits to prove the second line.

For a fixed algebraic unit α the injective product persists at a nonzero prime-field reduction if (kD)^d M(α)^(kD−1)<p. A nonzero native signed difference has nonzero integral norm at most this quantity, and therefore survives the reduction.

## A lower bound independent of the packet coefficients

Suppose F=T^D A±A* is irreducible and monic, with A monic of degree a≥1, A(0)≠0, A* its reversal, and D>a. Then d=D+a, F has unit constant coefficient, and A,A* are coprime by irreducibility. Any irreducible factor of A is nonreciprocal with nonzero constant coefficient, so any root β of it qualifies.

There is an absolute η>0 such that H_w(β)≥ηw at every w. For a nonunit algebraic integer all binary sums are distinct, since a nonzero signed relation trimmed at its ends is monic up to sign with unit constant coefficient. For a unit, use Smyth's nonreciprocal gap and the degree-uniform binary entropy bound h(β)≥c min(1,ln M(β)), where h(β)=inf_n H_n(β)/n by subadditivity. The finite-mask maximum-atom estimate in the issue also gives this input. [Smyth](https://doi.org/10.1112/blms/3.2.169) · [Binary entropy bound, Theorem 5](https://arxiv.org/pdf/1510.04043) · [Gaussian estimate on finite masks](https://github.com/1337isnot1337/solved-conjectures/blob/2e2b2f7b6115b89260263207564c5e4388ceea84/research/lehmer-mahler-measure/independent-alphabets-in-consecutive-binary-blocks.md)

For any degree-d algebraic unit α with m=ln M(α), half-unit boxes in its real and complex embeddings give

    ln |S_N(α)| ≤ (N−1)m+d ln(CN)                                      (2)

for an absolute C. Each real coordinate, or each of the two coordinates at a complex place, is bounded by N max(1,|σ α|)^(N−1). Distinct algebraic integers in the same box of side 1/2 would differ at every embedding by modulus less than one, contradicting the integral norm.

Combining (1) and (2) yields, for every admissible k,

    m ≥ [w/(kD)][ln 2+(k−1)h(β)]−[d/(kD)]ln(CkD).                     (3)

In particular there are absolute c₁,c₂>0 such that

    a ln(2d) ≤ c₁ D    implies    ln M(F) ≥ c₂.                         (4)

Take k=⌈K ln(2d)⌉ with K sufficiently large in terms of η only. Since d/D<2, the last term of (3) is at most η/8 at large d. For c₁ sufficiently small we have w≥D/2, so the positive term is at least η/2, taking η≤ln 2. Shrink c₁ to make the hypothesis void at any remaining bounded degrees. More generally if a ln(2d)/D→0, choose k/ln(2d)→∞ sufficiently slowly that ka/D→0. Then ln M(F)≥h(β)−o(1) for any choice of eligible β along the sequence. An earlier estimate in the issue uses the number of exterior roots of A; (4) has no condition on this count. [Exterior-root estimate](https://github.com/1337isnot1337/solved-conjectures/blob/2e2b2f7b6115b89260263207564c5e4388ceea84/research/lehmer-mahler-measure/periods-and-exterior-roots-of-reciprocal-end-blocks.md)

General reciprocal irreducibles can have nonzero coefficients throughout the middle. Obtaining a suitable auxiliary two-packet relation at every remaining root is open.

## Rank of two separated intervals at a small reciprocal unit

Let α be a reciprocal nontorsion unit of degree d and m=ln M(α). Suppose two disjoint intervals of powers, [0,a] and [D,D+a] with D>a, satisfy any nonzero rational linear dependence. Trim the zero terms at the ends of the two coefficient polynomials (shifting the separation by at most a), and cancel their common polynomial. For 2a<d, none of the cancelled factors vanish at α. Neither block can vanish by itself. We obtain α^b P(α)=Q(α), with |b−D|≤a, P,Q coprime over the rationals, both nonzero at zero and of degree at most a. Since α and α⁻¹ are conjugate, the Laurent polynomial

    P(T)P(1/T)−Q(T)Q(1/T)

vanishes at α. After multiplication by T^a its degree is at most 2a<d, so it is identically zero. Its extreme nonzero coefficients show that the two degrees coincide. Coprimality now forces Q=±P*: indeed P divides the reversal of Q and their degrees agree; substitution back into the identity forces the proportionality constant to have square one. If P is constant, α^b=±1, impossible. Hence P has a nonzero nonreciprocal root β with Q(β)≠0. If β is not an algebraic integer unit then its fair binary words are injective by the signed-polynomial argument above, including the nonintegral case. Thus the same absolute η applies. Clear rational denominators in P,Q to apply (1).

In particular there are absolute c,c′>0 such that, for D≥d and a ln(2D)≤c d, the existence of such a dependence forces

    D ln M(α) ≥ c′ d.                                                    (5)

Indeed take k=⌈K ln(2D)⌉ as before and w=min(b,d−(k−1)a)≥d/2. Equations (1) and (2), at width kb, give kb m≥(k−1)ηd/2−d ln(Ckb). Choose K sufficiently large and use b≤D+a≤2D. Uniformity for bounded D follows by taking c small enough that a≥1 is excluded; at a=0 a dependence is torsion. This conclusion rules out all rational dependences between those two whole subspaces when Dm<c′ d, regardless of coefficient heights or the factorization of an auxiliary relation. At any prime reduction preserving their binary endpoints it implies exact joint recovery of binary words on those two intervals. Linear independence is asserted in characteristic zero.

## Comparison with the full measure of a moving seed

In the irreducible two-packet case, if a ln(2d)/D→0 and either ln M(A) or ln M(F) stays bounded, then

    ln M(F)−ln M(A) → 0.                                                 (6)

In particular for any such sequence the lower limit of M(F) is at least the plastic number, the real root of T³−T−1. We use a larger integer alphabet for this auxiliary number-theoretic conclusion.

For a monic integer seed A with nonzero constant coefficient, any B₀>0 and ε>0, there is an integer J depending only on B₀,ε such that the number of length-w polynomials with digits in [−J,J] modulo A is at least exp(w[min(ln M(A),B₀)−ε]). For s=ln M(A)<ε this is automatic. Otherwise reverse all the input words and take the real companion C of the monic polynomial of reciprocal exterior roots of A, counted with multiplicity. Its characteristic polynomial divides A* over the reals. It is stable and |det C|=b=exp(−s). For a cyclic vector v₀ its Gramian K=Σ_{j≥0} C^j v₀v₀ᵀ (C^j)ᵀ is positive definite. For L=K^(−1/2) C K^(1/2), u=K^(−1/2)v₀, we have LLᵀ=I−uuᵀ, and ||u||=σ=√(1−b²) by determinants. Thus σ is bounded below for s≥ε. The image of the standard Gaussian under L has standard deviation b in direction u, and is standard in perpendicular directions. [Companion construction](https://github.com/1337isnot1337/solved-conjectures/blob/2e2b2f7b6115b89260263207564c5e4388ceea84/research/lehmer-mahler-measure/binary-entropy-at-small-mahler-measure.md#stable-companion-and-entropy)

Write φ_v for the centered one-dimensional Gaussian density of standard deviation v. Choose j in [−J,J] with probability proportional to t φ_σ(jt), and add jt u/σ after applying L. At axial coordinate y the one-step density divided by the standard Gaussian density is at most

    [Σ_{j∈Z} t φ_(bσ)(jt−σ²y)] / [Σ_{|j|≤J} t φ_σ(jt)].

Indeed φ_b(y−z)φ_σ(z)=φ_1(y)φ_(bσ)(z−σ²y). The Riemann-sum discrepancy for any translate of φ_v is at most t times its total variation, at most Ct/v. Given τ>0 take t small, then Jt large, to make the denominator at least 1−τ uniformly for the allowed σ≤1, by Gaussian tails and the discrepancy bound. The numerator is at most 1+Ct/(bσ).

Iterating the density domination w times and comparing at the center of a mixture component of mass p gives p≤[(b+Ct/σ)/(1−τ)]^w; each component is a translate of the Gaussian image under L^w, with peak height b^(−w) times the original. Choose τ,t in terms of ε,B₀ to make (b+Ct/σ)/(1−τ)≤exp(ε)max(b,exp(−B₀)) uniformly. Two polynomials identical modulo A have reversals, taken at the same width, identical modulo A*. Their digit sums on the companion coincide. Thus the inverse maximum component mass bounds the number of residues from below as claimed.

In the folded polynomial W read each later U_i mod A in the rational polynomial quotient. Multiplication by B(T)^i is invertible there by coprimality. Select one representative per residue in each later slot, and allow all [−J,J] words in the first. The embedding count now loses d ln(C(1+J)kD). For fixed ε,B₀ and hence fixed J choose k/ln(2d)→∞ with ka/D→0. We obtain

    ln M(F) ≥ min(ln M(A),B₀)−ε−o(1).

If ln M(F) stays bounded, choose B₀ greater than that bound plus two and first use ε<1. This forces ln M(A) to stay bounded. Taking ε arbitrarily small gives the one-sided comparison on bounded-measure sequences. Smyth's lower bound on a nonreciprocal factor gives the stated lower limit, applying the result to any subsequence with bounded target measures.

For the reverse bound there is no unit-circle root of A by coprimality. On that circle let ψ be a continuous argument of ∓A*/A. Its total variation is at most 2πa, since the ratio for each root λ is (1−conj(λ)z)/(z−λ) and traverses the unit circle monotonically once. With normalized angular measure, ln M(F)−ln M(A) is the integral of ln|1−exp(i(Dθ−ψ(θ)))|. Truncate the logarithm below at −K, K≥1, and call the continuous periodic result g_K. Its mean is at most C exp(−K), since the full logarithm has mean zero and |1−exp(iθ)|≥2|θ|/π for |θ|≤π. Subtract the mean and integrate a periodic primitive along Dθ−ψ(θ). The full-period integral of its derivative is zero; hence the angular average of the mean-subtracted composite is bounded in absolute value by (a/D) times the supremum norm of the mean-subtracted g_K. Consequently

    ln M(F)−ln M(A) ≤ C[exp(−K)+(a/D)(K+1)].

Taking K=max(1,ln(D/a)) proves an upper error tending to zero whenever a/D→0, completing (6).

## A discriminant-sensitive binary test

For the fair binary lower bound (3), let G=max(0,ln d−d^(−1)ln|disc F|). The finite-time Shannon estimate in [the posterior carry bound, (3)](posterior-carries-across-disjoint-binary-blocks.md) and the usual asymptotic upper bound h(α)≤m give

    H_N(α) ≤ N m + (d/2)[G+ln(1+N/d)] + dm + Cd.                      (8)

Here each squared radius s_σ(N)² can be bounded by N, using negative powers at expanding places and nonnegative powers elsewhere. In the irreducible two-packet case, (4) consequently also holds under a(1+G)≤c₁D, with absolute constants. Indeed choose k=⌈K(1+G)⌉ and w≥D/2 by making c₁ small. Substituting N=kD in (8) and (1), and dividing by kD, gives a positive absolute lower bound on m once K is sufficiently large: d/D<2, G/k≤1/K and ln(1+k)/k≤ln(1+K)/K for k≥K. In particular a seed with a fixed sufficiently small fraction of the physical slot length already suffices when G is bounded by a fixed constant. This discriminant test uses binary entropy and does not require a bound on the size of the coefficients.

At a slow high-order prime, (5) also applies to the original word. Let N=⌈log₂ p⌉, ord_p(x)>√p, and h=E_N(x)/N be below the small absolute threshold of [the all-mask comparison, (4)](how-much-spacing-separates-actual-consecutive-binary-blocks.md). Take a reciprocal marked irreducible factor with root α, degree d and m=ln M(α). When D≥d, a ln(2D)≤cd, Dm<c′d and D+a<N, let J consist of [0,a] and [D,D+a]. The bits on J have distinct native sums at α by (5). Their remainders modulo the full comparison polynomial are distinct since it is divisible by the marked factor. Thus the conditional entropy of all |J| bits given their modular sum is at most C|J| exp(−c₃ exp(c₄/h)). This bounds the entropy lost per selected bit even as |J| grows. Exact injectivity follows if d ln(2a+2)+(D+a)m<ln p: every nonzero signed difference then has norm of magnitude less than p. Both guarantees concern the given physical intervals.

## The measure comparison also holds when the polynomial factors

Conclusion (6) needs no irreducibility hypothesis on F=T^D A±A* itself. Here A is monic integral, A(0)≠0, a=deg A, a ln(2(D+a))/D→0, and either sequence of logarithmic measures stays bounded. No positive lower bound on a common reciprocal factor is implied.

First suppose gcd(A,A*)=1, put B=∓A*, and let F₀ be the squarefree part of F. The identity

    TA F′−(D A+TA′) F = (D A+TA′)B−TA B′

shows that deg gcd(F,F′)≤2a. The right side is nonzero since its leading coefficient comes from DAB when A,B have the same degree. Hence D−a≤deg F₀≤D+a. Apply the alphabet construction to remainders modulo F₀ in place of evaluation at one root. Multiplication by A^(k−1) is invertible in the rational quotient since A has no root in common with F. The degree bound on W uses w=min(D,deg F₀−(k−1)a). Therefore w/D→1 with the previous choice of k, and W is recovered from its remainder. The same selection of representatives modulo A works. The embedding-box upper bound also holds for this monic squarefree quotient: two unequal remainders differ nontrivially at some irreducible factor, and the integer norm in that factor alone rules out their occupying the same box. Counting all coordinates gives (2) with degree and measure of F₀. Since ln M(F₀)≤ln M(F), this proves the same lower comparison. The angular upper estimate was independent of factorization.

In general take the monic greatest common divisor G of A and A*. Its multisets of roots with multiplicity are closed under inversion. Every root and its reciprocal are algebraic integers (both are roots of the monic A), so G has constant coefficient ±1, and G*=±G. Dividing A by G gives a monic integer C with gcd(C,C*)=1. The logarithmic measures of A and F both include exactly the same additive contribution ln M(G) in this factorization: F=G(T^D C±C*), with the sign adjusted if necessary. Subtract this contribution and apply the coprime comparison to C, whose degree is at most a. If C is constant the difference of measures is zero. This proves the extension. In particular whenever gcd(A,A*)=1 and A is nonconstant, the lower-limit plastic-number bound holds also for the measure of the whole polynomial F even if it factors. A bound for the product of the measures of its irreducible factors does not supply the same bound on each individual factor.

## An explicit uniform rate

For all monic integer A with A(0)≠0 and D>a=deg A≥1, write s=ln M(A). Without a hypothesis on factorization or on s, the preceding argument gives

    |ln M(T^D A±A*)−s| ≤ C(1+s) √[a ln(2D)/D]                            (9)

with an absolute C. Remove the common reciprocal factor as above; its logarithmic measure cancels, and the remaining seed degree and measure only decrease. Use the original a as an upper bound and set v=√[a ln(2D)/D]. The bound ln M(F)≤s+ln 2 follows from |F|≤2|A| on the circle, so v bounded below is harmless. For small v the directional upper estimate above is O(v). The lower bound is trivial if the residual seed has logarithmic measure at most v. Rename its logarithmic measure s.

When s>v use b=exp(−s), σ=√(1−b²)≥c√v, a mesh of step t=c₀ v bσ, and J=⌈C√ln(2/v)/t⌉. The Gaussian tail and mesh discrepancy make the denominator at least 1−Cv, while b times the numerator is at most b(1+Cv). Thus the maximum component mass at width w is at most exp[−w(s−Cv)]. The integer alphabet has ln(2J+1)≤s+C ln(2/v) uniformly.

Take k=⌊√[D ln(2D)/a]⌋. Then ka/D≤v, ln(2D)/k≤Cv and ln(kD)=O(ln(2D)). In the squarefree construction w≥D−ka, so w/D≥1−v. Use a single first-row representative and the available residue representatives for the other k−1 rows. The embedding-box cost divided by kD is at most C[s+ln(2/v)+ln(kD)]/k since the squarefree degree is at most 2D. Also ln(2/v)=O(ln(2D)) and 1/k=O(v). Thus the lower bound is s−C(1+s)v. Restoring the common factor proves (9), including the constant residual seed case. For bounded s this gives absolute convergence. For unbounded s it gives a relative estimate when v→0.

A separate argument using the zeros rather than the digit alphabet improves the width condition: coprime end packets have a uniform gap already at D≥Ca, and the bounded-measure comparison holds at a/D→0. The proof controls the local number of roots retained inside the unit disk through an integer resultant. [Exterior-root comparison for moving packets](following-the-exterior-roots-of-a-moving-reciprocal-packet.md)

Some restriction on the ratio is necessary for a theorem about the whole two-packet polynomial that allows cyclotomic outputs. For instance take A=T³−T−1, D=7 and the minus sign. Direct multiplication gives

    T⁷ A−A* = (T−1)³(T+1)(T²+T+1)(T⁴+T³+T²+T+1).

The seed and its reversal are coprime, the seed measure is the plastic number, and the resulting polynomial has measure one. Replacing T by T^j retains both measures and the ratio D/a=7/3 in arbitrarily large degrees. For a squarefree instance at D/a=2 take D=6 instead; the product is (T−1)Φ₃₀(T). These examples leave the gap question for general irreducible outputs open.
