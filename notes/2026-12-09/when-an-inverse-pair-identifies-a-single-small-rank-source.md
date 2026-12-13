# When an inverse pair identifies a single small-rank source

Fix C>0. Write Q=ln p, n=⌈CQ⌉ and let b be the largest number of the sites 1,x,…,x^{n−1} with distinct binary subset sums in the prime field. Suppose ordₚ(x)>max(2,Kb), where K is the absolute constant in the rank-sensitive source theorem. Put c₀=1/(4√(3 ln 2)). Along any sequence of such marks with n→∞ and

    ξ=limsup b ln n/[n√ln ln n] < 2c₀/C,                                (1)

there is eventually exactly one monic irreducible nontorsion unit polynomial through x whose native n-site binary rank is at most b. Its native rank equals b. The number of primes or residues admitting such a source remains open.

## Distinct labels at a common reduction

Let P₁,…,Pₖ be distinct monic irreducible integral polynomials, of total degree v and total log Mahler measure S. Put mₓ equal to the number of labels vanishing at x modulo p. Then

    (ln p) Σₓ mₓ(mₓ−1) ≤ ln|disc(∏ᵢPᵢ)| ≤ v ln v+2(v−1)S.               (2)

For each i<j, multiplication by Pⱼ on ℤ[T]/Pᵢ has determinant of absolute value |Res(Pᵢ,Pⱼ)|. Modulo p its cokernel has dimension deg gcd(Pᵢ,Pⱼ mod p), at least the number of distinct common roots in the prime field. Thus that many Smith entries are divisible by p. The discriminant of the product contains the square of every pairwise resultant, and all individual discriminants are nonzero integers. Summing proves the first inequality, also when some reductions have repeated factors. For the second, the row of the v-column Vandermonde at a root z has Euclidean norm at most √v max(1,|z|)^{v−1}. Square Hadamard's determinant bound.

Suppose each label is reciprocal, has degree ≤D and log Mahler measure ≤s, and passes through one x≠x⁻¹. All k labels also pass through x⁻¹, so (2) gives

    2(k−1) ≤ D ln(kD)/Q+2kDs/Q.                                         (3)

If D=o(Q) and Ds=o(Q), use ln k≤k−1 to get 2(k−1)≤(1+o(1))D ln D/Q+o(1), uniformly in k. In particular, whenever limsup D ln D/Q<2 there is at most one such label. If s→0, [Smyth's nonreciprocal gap](https://doi.org/10.1112/blms/3.2.169) ensures reciprocity for every nontorsion irreducible unit under consideration.

Under (1) the [all-prime source and faithful-window theorem](how-small-binary-rank-prevents-any-extra-return-at-the-original-prime.md) supplies a label with native rank b. Any nontorsion unit label of native rank ≤b has degree d≤b since the first min(d,n) sites are independent. Its log measure is O_C(b/n) by the [finite-width native rank bound](../../solved-conjectures/research/lehmer-mahler-measure/periodic-dissociated-powers-and-the-mahler-gap.md). The [prime-direction bound (1)](dissociated-original-sites-from-several-prime-directions.md) gives d≤(1/c₀+o(1))b/√ln(n/b), uniformly for all these candidates. Taking D to be the maximum such degree and s a common measure bound gives limsup D ln D/Q≤Cξ/c₀<2, D=o(Q) and Ds=o(Q). Equation (3) proves uniqueness at this mark without removing any primes.

## How long the forward and reversed words keep their common source

Suppose b=o(n), retain the same order assumption and take the selected marked source P of the faithful-window theorem, with H=ln M(P) and root α. Here H→0 and P is eventually reciprocal. Observe the two original words with the same digits, evaluated at x and x⁻¹. Multiplication of the second observation by x^{N−1} turns it into the length-N word with all digits reversed.

For finite ξ, every fixed η satisfying 0<η<2−Cξ/(2c₀) gives exact equality of the joint and native binary partitions at all widths ≤⌊ηQ/H⌋ for sufficiently large p. This also holds on every subset of those sites. Indeed a signed difference W vanishing at both residues has (T−x)(T−x⁻¹) dividing its reduction and that of P. The multiplication argument used in (2) gives p² dividing Norm W(α) if the norm is nonzero. Native zeros always reduce to joint zeros. The [reflected norm estimate and its width calculation, (3)](how-small-binary-rank-prevents-any-extra-return-at-the-original-prime.md#comparing-every-word-by-its-norm) give limsup ln|Norm W(α)|/Q≤η+Cξ/(2c₀)<2 uniformly in nonzero norms. This computation only uses the degree bound of that theorem and bounded η. In particular, for every b=o(n), t=ordₚ(x) satisfies tH≥2Q−d ln 2, by applying the same divisibility to Tᵗ−1 and bounding each conjugate factor by 2 max(1,|αᵢ|)ᵗ.

At ξ=0 let μ_N be the joint law of the two fair words and H_q its Rényi entropy. Uniformly in N≥0 and 0≤q≤∞,

    H_q(μ_N)=min(NH,2Q)+o(Q).                                            (4)

Here d ln n=o(Q). Up to width 2Q/H the native embedding boxes bound support entropy by NH+d ln(2+4N)=NH+o(Q), since Dobrowolski gives ln(2+2Q/H)=O_C(ln n). The joint state space has size p². Native minimum entropy at width N is at least NI(H), with I(H)/H→1. Through width (2−o(1))Q/H the joint partition is exactly native by the same norm comparison. Minimum entropy is nondecreasing upon adjoining independent digits, so it stays ≥2Q−o(Q) thereafter. These are the [single-source endpoint bounds (4)–(5)](../../solved-conjectures/research/lehmer-mahler-measure/from-one-heavy-binary-fiber-to-the-entire-prime-cycle-entropy-profile.md#following-the-same-source-to-later-widths) applied with joint capacity 2Q. Both margins have the same entropy by reversal. The individual prime-cycle profile and (4) give their Shannon mutual information as 2 min(NH,Q)−min(NH,2Q)+o(Q), uniformly in N. It is Q−o(Q) when NH/Q tends to one and o(Q) when liminf NH/Q≥2.
