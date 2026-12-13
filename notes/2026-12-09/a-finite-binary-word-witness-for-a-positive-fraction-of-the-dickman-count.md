# A finite binary-word witness for a positive fraction of the Dickman count

Use n, δ, ρ and A(g,U) from the [consecutive-powers theorem](how-many-slow-multipliers-fit-in-consecutive-powers-of-a-generator.md). Take δ>0 sufficiently small, in particular δ<1/3. For 0<λ≤1 let

    J = ⌈C(δ) λ⁻¹ ln⁷(3/λ)⌉.                                            (1)

Here C(δ) depends only on δ. For fixed 0<θ<1 take U=⌊exp(n^θ)⌋. There is a density-one set of primes with the following property. If infinitely many primes in this set have some g with |A(g,U)|≥λρ(1/θ)n, then some nontorsion algebraic unit β and some j≤J satisfy

    |Sⱼ(β)| < 2^{δj}.                                                    (2)

Absence of a witness through J therefore puts the count below λρ(1/θ)n for every g on a density-one set. The bound J is independent of θ. Each candidate in (2) is a root of a nonzero signed polynomial of degree <j. For a specified J one can factor finitely many integer polynomials and count the binary sums exactly in their quotient rings.

Conversely, any one witness at any finite width forces a positive fraction of ρ(1/θ)n slow, equal-order powers on a positive proportion of primes in every large dyad, for each fixed θ. The fraction and prime proportion can depend on the witness and on δ, independently of θ.

## Bounding the length of the word

Choose the density-one set to have both the pairwise power equalities and exact preservation of the entire length-n binary partition at each selected lift. In particular |Sₙ(αₐ)|≤p^δ. [Exact native transfer, equation (2)](../../solved-conjectures/research/lehmer-mahler-measure/counting-small-binary-supports-at-a-fixed-positive-exponent.md)

Take a sequence of lists reaching the threshold. Use the field K of stable powers of the labels, its degree s, and Tₛ=Cδ ln³(3s) in the consecutive-powers theorem. The bound |A|≤nTₛ/s bounds s at fixed λ,δ,θ. Pass to a subsequence of constant s. For each integer 1≤k≤Tₛ the relevant e=[ℚ(αₐ):K] are distinct divisors of Rk with Rk≤UnTₛ. Apply the interval divisor bound (4) there with 0<e≤n/s. After taking the prime limit and dividing by ρ(1/θ), one gets λ≤Tₛ/s. In particular s≤C₁(δ) λ⁻², since ln³(3s)≪√s. Apply (4) again to e≤λn/(2Tₛ). All k together account for at most (λ/2+o(1))ρ(1/θ)n positions with such an e. On every sufficiently large list of the subsequence one can choose α=αₐ with e>λn/(2Tₛ).

Put F=K(μ∞), adjoining all roots of unity. Let l=[F(α):F]. Since αᵉ∈F, the Galois group over F acts on α by a subgroup of e-th roots of unity of order l. Hence β=αˡ∈F and [ℚ(α):ℚ(β)]=l. For the equality, the binomial for α over ℚ(β) gives the upper bound l, while extension of scalars to F gives the opposite inequality. In particular H(β)=H(α)≤C₀δ and K⊆ℚ(β). The relative degree d'=[ℚ(μ∞,β):ℚ(μ∞)] is at most s since β belongs to F. The relative Dobrowolski inequality for the rational ground field gives d' h(β)≫ln⁻⁴(3d'). Apply its finite version over a cyclotomic field attaining that degree. Consequently

    [ℚ(β):ℚ] = H(β)/h(β) ≪ C₀δ s ln⁴(3s),
    l = se/[ℚ(β):ℚ] ≥ c(δ) λ n/ln⁷(3/λ).

This also bounds the degrees of the possible bases β at fixed λ and δ. [Abelian relative height inequality, Theorem 1.3](https://www.esi.ac.at/preprints/esi1848.pdf#page=4)

Split the n binary sites into l residue classes. Over ℚ(β), the powers 1,α,…,αˡ⁻¹ are linearly independent. Thus |Sₙ(α)| is exactly the product of the supports |Sⱼ(β)| for the l classes, of lengths j=⌊n/l⌋ or ⌈n/l⌉. Every positive class length is at most J for a suitable C(δ). Since p is odd and n=⌈log₂p⌉, the log of the product is at most δ ln p, strictly smaller than δ n ln 2. At least one positive class length therefore satisfies (2). Its support is smaller than 2ʲ, so two binary words at β coincide, giving the signed polynomial. For rational δ the comparison in (2) also uses only integer arithmetic, by raising to the denominator of δ.

## Recovering the count from one witness

Given (2), submultiplicativity of binary support under concatenation gives some h<δ ln 2 and m₀ with ln |Sₘ(β)|≤hm for every m≥m₀. Tile with length j and bound the remaining fewer than j digits by the full binary count. Use the fixed source β in the smooth-denominator construction in the consecutive-powers theorem. The proportion of completely split primes is positive, and its elementary norm estimate ensures the reduced source has order exceeding √p/ln p there outside a density-zero set. Splitting the n digits into b classes costs at most hn<δ ln p for sufficiently large p. All selected powers have that same order. This proves the converse.

For any fixed λ the test in (1) is finite. A uniform sublinear count at fixed θ requires controlling these witnesses as λ tends to zero.
