# The outer annular moment at the sum of two affine multipliers

Let n=⌈log₂p⌉. For z∈Fₚ× let D_z be the transition matrix of v↦zv+B−B′ with independent fair bits, and K_z its principal submatrix after deleting 0. Define two real observables

    A(z) = [D_zⁿ(I+D_z)⁻¹]₀₀,
    F(z) = 1 − ∑_{λ∈Spec(K_z), |λ|>1/2} λⁿ.

The sum uses algebraic multiplicities, including the largest eigenvalue. A is the Abel boundary value of the delayed return at angle π. F uses the punctured eigenvalues in one outer annulus.

Fix 0<ε,ξ<1. There exist τ,c>0 such that for all but O(X^(1−c)) primes in X<p≤2X the following tests hold simultaneously.

* Suppose x,y have orders at least (log₂p)² and min(A(x),A(y))≥p^(−τ). Unless y=−x or y/x has exact order three, z=x+y satisfies A(z)≤p^(−1+ε) and |F(z)|≤p^(−1+ε).
* The same conclusions hold when the input test is min(|F(x)|,|F(y)|)≥p^(−τ) and both input orders are >p^ξ.
* For either input test, in the nonexceptional case the order of the output is >p^(1/2−ν) for any fixed 0<ν<1/2 specified before τ,c.

These statements restrict which parameters can carry large scattering responses at the same prime. An upper bound for the number of such parameters at one large exact order would still be needed for Lehmer.

## Comparing each observable with the collision probability

Write uₙ(z)=D_zⁿ(0,0). For every z≠0,

    uₙ(z)/2 ≤ A(z) ≤ 3uₙ(z)/4.                                       (1)

The real part of the delayed return on the unit circle follows from the nonnegative second differences of the return probabilities. At angle π the alternating series gives the stated constants. [One physical scattering frequency](../../solved-conjectures/research/lehmer-mahler-measure/the-fair-binary-collision-at-one-physical-scattering-frequency.md#convexity-in-the-delay)

For each fixed ξ>0, uniformly at orders q>p^ξ,

    uₙ(z)−p^(−1+o(1)) ≤ F(z) ≤ n uₙ(z)+p^(−1+o(1)).                 (2)

For arbitrary fixed 0<a<ξ, use blocks of length T=⌈p^a⌉. Bourgain's short exponential-sum theorem applies to a single base with exponent a/2 since its order and T both exceed p^(a/2). It gives power-saving additive discrepancy along every such block by Erdős–Turán. The clipped logarithm of cos²(πt) has variation O(ln p) at clipping level −3 ln p and agrees with its grid values for odd p. Hence the average logarithm of the nonconstant Fourier weights in every block is −ln 4+O_a(p^(−c_a)). [Bourgain, Theorem 3.2](https://www.numdam.org/item/10.1016/j.crma.2004.06.013.pdf#page=5)

The Jensen estimate in the radial proof now applies at r₀=e^(1/n)/4. On |w|≤4e^(−1/(2n)) the cofactor det(I−wK_z)/det(I−wD₀) is bounded by exp(O(T)), where D₀ is D_z on nonconstant frequencies. The resolvent of wD₀ sums in blocks of size T whose norms decay geometrically, by the block estimate. Shorter initial blocks cost at most 4^T. The cofactor is analytic on that disk and equals one at zero. Jensen bounds the number of |λ|>r₀ by O(nT). Taking a arbitrarily small at fixed ξ gives p^o(1) such eigenvalues. Thus the sum of |λ|ⁿ for |λ|≤1/2 is at most p r₀ⁿ + p^o(1)2^(−n)=p^(−1+o(1)). [Radial cofactor argument](../../solved-conjectures/research/lehmer-mahler-measure/the-angular-resonance-count-for-a-single-deleted-affine-state.md#fourier-cycles-and-both-sides-of-the-annulus)

Since zⁿ≠1 at these orders, every noise word of length n has a unique closed starting vertex and Tr D_zⁿ=1. In Tr D_zⁿ−Tr K_zⁿ one counts the closed paths hitting 0. Those starting at 0 have total weight uₙ(z). A union bound over the n cyclic choices for such a start gives an upper bound n uₙ(z). Restoring the omitted small eigenvalues proves (2). [Trace and annular moment](../../solved-conjectures/research/lehmer-mahler-measure/which-annulus-of-punctured-resonances-determines-binary-collision-entropy.md)

## Passing from two large responses to one small response

Either input test gives uₙ(x),uₙ(y)≥p^(−2τ) for p sufficiently large, taking τ<1/4. If b is the maximum cardinality of a dissociated set of the n power sites at one such input, conditioning on the other bits gives uₙ≤2^(−b). Thus b/n≤2τ. The number of distinct binary word values satisfies |Sₙ|≤∑_{i≤b}binom(n,i)≤2^{n H₂(2τ)}, for binary entropy H₂. Choose τ small enough to meet the fixed support threshold δ in the two-input growth theorem with output error ε/2. In the nonexceptional case that theorem gives uₙ(x+y)≤p^(−1+ε/2). Equation (1) already proves the assertion for A at the sum. [Dissociated sites and the binary Sauer bound](counting-power-cayley-eigenvalues-at-a-fixed-cutoff.md) · [Two-input growth theorem](binary-growth-at-sums-of-several-slow-multipliers.md)

For the order test let J≤X^(Γ(δ)+o(1)) be the source list in that proof. At most J² candidate native sums γ occur. Each surviving nonexceptional sum has nonzero γ and positive logarithmic Mahler measure by the native classification. For any integer 1≤k≤(2X)^(1/2−ν) the nonzero norm of γᵏ−1 has logarithm at most n_max²(ln 2+k ln(2e)), where n_max=⌈log₂(2X)⌉. A zero after reduction forces the prime to divide this norm. Summing the dyadic prime divisor bounds over k and the list costs X^(1−2ν+2Γ(δ)+o(1)) exceptional primes. Choose δ even smaller so 2Γ(δ)<ν, and choose τ using that δ. The output now has order >p^(1/2−ν) simultaneously at all retained primes. Equation (2) at this fixed exponent gives |F(x+y)|≤p^(−1+ε). All discarded prime sets have a power saving.
