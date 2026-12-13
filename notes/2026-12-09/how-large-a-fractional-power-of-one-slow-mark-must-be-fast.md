# How large a fractional power of one slow mark must be fast

Let n=⌈log₂ p⌉, and let Eₙ(x) be minus the natural logarithm of the collision probability of independent fair binary sums on 1,x,…,xⁿ⁻¹ in the prime field. On each dyad X<p≤2X prescribe h=h(X)→0 and U=U(X)≥1. There are absolute c,K>0 with the following property. Write Φ(h)=exp[c h^(−1/3) ln(1/h)]. Outside o(X/ln X) primes, for every z of order >Khn with Eₙ(z)≤hn, and every y satisfying yᵛ=zᵘ, 1≤v≤U, 1≤|u|≤U and gcd(u,v)=1, one has

    max(|u|,v) ≥ n/Φ(h)   ⇒   Eₙ(y) ≥ ln p − 3 ln(2U) − o(ln p).      (1)

The error is uniform and independent of U. Along either coordinate axis, where v=1 or |u|=1, the coefficient 3 may be replaced by 2. In particular, for every U=p^o(1) the indicated individual multipliers have collision entropy (1−o(1))ln p. For integer powers of one such z the conclusion Eₙ(zᵘ)≥(2ε−o(1))ln p holds throughout n/Φ(h)≤|u|≤X^(1/2−ε), for any fixed 0<ε<1/2. No order assumption on y is needed. The [previous test on two fractional powers](when-fractional-powers-can-both-have-small-binary-entropy.md) bounded the sum of two entropies at max(|u|,v)>C n ln⁴(2n). The [fixed primitive source formula](../../solved-conjectures/research/lehmer-mahler-measure/binary-sums-at-power-preimages-of-a-fixed-unit.md#the-contributions-of-the-residue-classes-of-exponents) gives the exact characteristic-zero profile for u=1.

## The degrees after powering and taking a root

A dissociated mask of size b forces Eₙ(z)≥b ln 2 by conditioning on the remaining digits. The [rank-sensitive source catalogue, (6)](dissociated-original-sites-from-several-prime-directions.md#counting-small-rank-multipliers-at-a-prime-and-across-a-dyad) therefore associates to each z in (1) a marked irreducible nontorsion unit polynomial P of degree d≤D and logarithmic Mahler measure H≤C₁h. Across the dyad the number J of possible polynomials, counting the two possible widths, satisfies

    D ≪ hn/√ln(1/h),          ln(2J) ≪ 1+h²n/√ln(1/h).                 (2)

One may use the maximal dyadic width in these bounds and increase K by an absolute constant. If the rank envelope rounds below one there are no eligible marks.

For a root α of P put K₀=ℚ(α). In its unit group write α=ξγᵗ with ξ torsion and γ primitive modulo torsion. For u≠0 put Kᵤ=ℚ(αᵘ), δ=[Kᵤ:ℚ], and g=gcd(v,t). If βᵛ=αᵘ, write d′=[ℚ(β):ℚ] and H′=ln M(β). Then

    d′ ≥ δv/g,                    H′ ≥ δ|u|H/(dg).                       (3)

Indeed let e=[K₀(β):K₀]. Take the relative norm and apply an integer homomorphism on the units of K₀ modulo torsion sending γ to one. This gives v | eut, hence v/g | e. The two fields ℚ(β) and K₀ contain Kᵤ in their intersection, so [K₀(β):ℚ(β)]≤d/δ. The degree bound follows. The absolute Weil height of β equals |u|H/(vd), which proves the second assertion. If α is primitive modulo torsion and Kᵤ=K₀, both bounds are equalities.

The unit η=Norm from K₀ to Kᵤ of γ has degree ≤δ, is nontorsion, and has logarithmic Mahler measure ≤H/t. For nontorsion, η^(ut) differs from (αᵘ)^[K₀:Kᵤ] by a root of unity. For the measure bound, sum positive logarithms over embeddings and use that the absolute Weil height of γ is H/(dt). [Dobrowolski’s inequality](https://doi.org/10.4064/aa-34-4-391-401), with bounded degrees included, gives H/t ≫ (ln ln(5δ)/ln(2δ))³. Consequently ln δ ≥ c₂(t/H)^(1/3)ln(t/H) when H is small. Uniformly in t≥1 and H≤C₁h, subtracting ln t and, if necessary, ln(1/H) still leaves at least 2c h^(−1/3)ln(1/h) for sufficiently small c. In particular

    δ/t ≥ Φ(h)²,                   Hδ/t ≥ Φ(h)².                         (4)

This uses the degree of the powered field even if a large power of α has many coincident conjugates.

## Simultaneous transfer of every individual word

For each catalogue polynomial P and each reduced u/v in the range, form the integral monic polynomial G=∏σ(Tᵛ−σ(α)ᵘ), where σ runs over the d embeddings of K₀. This also works at negative u since α is a unit. Its degree is dv and ln M(G)=|u|H. Given z,y with the stated relation, choose a reduction place and a conjugate of α reducing to z. Some root β of Tᵛ−αᵘ reduces to y. Its minimal polynomial F divides G, so (3) applies. Every native collision reduces at this root.

Take the signed difference W of two independent uniform n-bit words. For every distinct irreducible factor F of G not dividing W, Res(F,W) is a nonzero integer. The log of the product of their absolute resultants is at most

    dv ln n + (n−1)|u|H,

by bounding W at all their conjugates. Indeed ln M(F)≥0 and the sum of the factor measures, including multiplicities, equals ln M(G). Omitting factors that divide W handles native collisions without a separability hypothesis. Every dyadic prime that adds a collision at any selected y beyond its native F divides this product. Sum over all P,u,v and both possible widths and take expectation in W. The sum over primes of the maximum extra collision probability is ≪ J n^C (1+U)³ for some absolute C, since each incidence costs at least ln X. On either axis the same sum is ≪ J n^C (1+U)². Markov's inequality leaves, outside O(X/(ln X)²) primes, an extra collision probability ≤X^(-1) J n^(C+3)(1+U)³, and the corresponding square bound on the axes. One exceptional set suffices for both estimates.

For the native word at β, conditioning on the last digits gives collision probability at most 2^(−min(n,d′)). Independently the [finite largest-atom inequality](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) gives exp(−n I(H′)), where I increases to ln 2 at infinity. On v≥n/Φ(h), (3)–(4) give d′≥n. On |u|≥n/Φ(h), they give H′≥Φ(h), since d≤n. Hence the native collision probability is at most exp[−(ln 2−o(1))n] in either case. Add the modular error above and use (2) to obtain (1).

## Counting slow exponents at different orders

Fix 0<ε<1/3. On another set excluding o(X/ln X) dyadic primes, simultaneously for all g₀∈𝔽ₚ×, the number of integers 1≤a≤X^(1/3−ε) for which z=g₀ᵃ has order >Khn and Eₙ(z)≤hn is at most

    D/Φ(h)².                                                            (5)

The orders of the eligible powers may differ. To see this, at a common reduction place choose a marked algebraic root for each eligible residue from (2). For every ordered pair of catalogue roots α,β and 1≤|u|,v≤U=X^(1/3−ε), remove primes where αᵘ−βᵛ≠0 reduces to zero. The absolute norm of this nonzero algebraic integer in the compositum has logarithm at most D²[ln 2+|u|h_abs(α)+v h_abs(β)], by the embedding product. Summing over the ≤(DJ)² pairs and all exponents costs at most X^(1−3ε+o(1)) primes. On the surviving primes every such equality lifts. For any two eligible exponents a,b the reduced pair u=b/gcd(a,b), v=a/gcd(a,b) therefore satisfies βᵛ=αᵘ with both native degrees ≤D, taking α above g₀ᵃ and β above g₀ᵇ. Equations (3)–(4) give v≤D/Φ(h)²; swapping the two gives the same for u. The [theorem of Balasubramanian and Soundararajan](https://matwbn.icm.edu.pl/ksiazki/aa/aa75/aa7511.pdf) gives two members of any set of at least two distinct positive integers for which one reduced numerator is at least the set size. Singletons obey (5) directly from d≥δ≥Φ(h)². This proves the count. The earlier [multiplicative-progression theorem](slow-generators-in-short-multiplicative-progressions-at-any-order.md) also allows translated higher-rank progressions, with its count taken at a prescribed exact order.

When the new and original residues coincide and ordₚ(z)>√p, a nontrivial fraction with zᵛ=zᵘ requires |u−v|≥ordₚ(z). This lies beyond the present near-full-entropy range and, along an axis, beyond the square-root budget in the prime sum. The bounds restrict the neighborhood of one hypothetical slow mark under rational powers. They leave the existence of the original mark open.
