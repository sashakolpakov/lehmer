# The number-field height of every rich dilation of a measured power interval

Put q=ln p, m=⌊√q⌋, t=⌈q/8⌉. Retain x of order above √p if its first m powers have at most exp(m/2) distinct binary sums. Choose any marked irreducible factor P of a trimmed signed return at those sites, and write α for a root, K=ℚ(α), d=deg P, H=ln M(P). Let r be the least radius such that B={h∈𝔽ₚ : ‖h xⁱ/p‖≤r for 0≤i<t} has at least √p elements. The argument uses the following [measured-radius estimates, (1)–(3)](the-overlap-of-a-square-root-sized-set-and-its-multiplicative-translate.md). At every sufficiently large prime, d≤m, H<ln 2, r‖P‖₁<1 and

    ln |B| = q/2+o(1) = q+d ln r−tH+O(d ln(2d)).

Let 𝔭 be the degree-one prime of K corresponding to α↦x. It is unramified and unique above this root since |disc P|≤dᵈ exp((2d−2)H)<p, by Hadamard. For y≠0 put

    M(y)=min {d h(θ) : θ∈K× is a unit at 𝔭 with residue y},

where h is absolute logarithmic Weil height. The set contains rational integers representing y, and Northcott finiteness gives the minimum. Then, uniformly in every such prime, mark and dilation,

    ln |B∩y⁻¹B| = (ln|B|−M(y))₊ + O(d ln(2d)).                           (1)

If |B∩y⁻¹B|>exp(Cd ln(2d)) for a sufficiently large absolute C, every nonzero surviving pair lies on a single number-field line, described below. For each fixed 0<δ<1/2,

    #{y∈𝔽ₚ× : |B∩y⁻¹B|≥|B|p^(−δ)} = p^(2δ+o(1)).                       (2)

The error tends to zero uniformly over the retained marks. The [earlier height formula for exceptional dilations](../../solved-conjectures/research/lehmer-mahler-measure/the-exceptional-dilations-of-a-slow-binary-endpoint-law.md) concerns projections of pairs of binary endpoints. Here the set consists of additive characters, has measured size near √p, and a small nonzero number of surviving pairs can occupy different lines.

## A lower bound for each lift

For θ with the stated residue, let O=ℤ[α], O_K the full ring of integers, J=O_K∩θ⁻¹O_K its denominator ideal and L=O+θO. Then L⊂J⁻¹ and reduction L→𝔽ₚ at 𝔭 is onto. The p characters of this quotient embed in the character torus of L. In standard real and complex coordinates the trace dual Lᵛ has covolume 2^(−2r₂)/covol(L), where r₂ counts conjugate pairs. Since covol(L)≥2^(−r₂)√|disc K|/NJ, the trace-dual covolume is at most NJ.

Use the product of real intervals and complex disks defined by

    |σz| ≤ [r/(4d)] min(1,|σα|^(−(t−1))) / max(1,|σθ|).

The first d power-basis traces of any difference in the box have magnitude <1, so a trace-dual difference, whose traces are integral, is zero. The box embeds in the torus. Its Haar probability is at least (r/(4d))ᵈ exp(−tH−d h(θ)), since d h(θ)=ln NJ+Σσ ln⁺|σθ|, with complex embeddings counted twice. Average a translate of the box and subtract one of the quotient characters in that translate. Their distinct differences have all t traces on both αⁱ and θαⁱ of size ≤r modulo one. Hence

    |B∩y⁻¹B| ≥ max(1,p(r/(4d))ᵈ exp(−tH−d h(θ))).

This proves the lower half of (1).

## Rigidity of the pairs

In initial-observation coordinates identify a∈K with v(a)=(Tr(aαʲ))₀≤ⱼ<d∈ℚᵈ. Write A for the shift matrix, so Av(a)=v(αa). Integrality of the initial vector corresponds to a∈L₀=Oᵛ=P′(α)⁻¹O. Let Λ⊂L₀ correspond to integer vectors reducing to the line through (1,x,…,x^(d−1)); its covolume in these coordinates is p^(d−1). At p the trace-dual lattice is the product of the unramified integer rings. The condition defining Λ says exactly that a modulo p is supported on the 𝔭-component, with entry h there if the vector is h(1,x,…,x^(d−1)). Indeed the two trace functionals on O/p agree on its power basis and its trace pairing is perfect.

For h∈B take the first d centered integer representatives to define a_h via v(a_h). The recurrence with P is exact up to time t because r‖P‖₁<1. Its initial vector is unique; a₀=0 and a_h has residue h at 𝔭. For h∈B∩y⁻¹B form (a_h,a_{yh}). In paired initial coordinates the corresponding congruence lattice consists of the inverse image of one line in 𝔽ₚ^{2d}, thus has covolume p^(2d−1).

Let t′=t−d+1 and let C be the symmetric convex body of real initial vectors whose t′ observations have modulus ≤rp. If two surviving pairs are linearly independent over K, their d simultaneous shifts by 1,α,…,α^(d−1) give 2d linearly independent rational vectors in the paired congruence lattice and in C×C. The shifts retain the modular slope y and all t′ observed positions. In any symmetric convex body containing s independent vectors of a rank-s lattice, counting in the cosets of their generated sublattice bounds the number of lattice points by (s+1)^s times the body's volume divided by the original covolume. Indeed the half-open fundamental parallelepiped of those vectors lies in s times the body, and its translates by points in one coset have disjoint interiors.

The first and last d observations in C give vol(C)≤(4rp)ᵈ exp(−(t−2d+1)H), by the stacked-minor estimate in the measured-radius proof. Consequently the K-independent case gives

    |B∩y⁻¹B| ≤ (2d+1)^(2d) vol(C)²/p^(2d−1)
              ≤ exp(O(d ln(2d))) |B|²/p.

Since |B|²/p=1+o(1), larger overlaps lie on a K-line. Any nonzero pair determines it, and its slope θ=a_{yh}/a_h is a unit at 𝔭 reducing to y. This is an exact identification before counting its height.

## The height cost on one line

Write U=O_KΛ for the saturation by O_K and I₀=[O_K:O]. Then [U:Λ]=I₀. Away from p the lattice Λ equals L₀ locally, where multiplication by P′(α) identifies the index with that of O in O_K. At p the component description above is already an O_K-ideal. In particular U is a fractional ideal. The lattice Γ=Λ∩θ⁻¹Λ is contained in U∩θ⁻¹U=UJ. Multiplication by J increases covolume by NJ. Thus in initial coordinates

    covol(Γ)≥p^(d−1) NJ/I₀,              ln I₀≤(ln|disc P|)/2=O(d ln(2d)).

Let T be the matrix for multiplication by θ. The initial vectors of the pairs on its line belong to Γ∩C∩T⁻¹C. The d shifts of one nonzero pair give d independent first vectors in this intersection. To bound the volume, put a=t−2d+1 and stack I,Aᵃ,T,AᵃT. The square root of its Gram determinant is at least

    ∏σ max(1,|σα|ᵃ)max(1,|σθ|).

Indeed A and T commute and admit a common unitary triangularization over ℂ. Their paired diagonal entries are (σα,σθ), since A has distinct eigenvalues and T is a polynomial in A over ℚ. Apply the corresponding unitary changes to all four row blocks and the input. In Gram–Schmidt on the columns, the earlier columns vanish in the ith row of each block. Thus the residual norm at i is at least √[(1+|σα|^(2a))(1+|σθ|²)]. Cauchy–Binet in the original real coordinates gives a d-row minor of size at least this determinant-volume divided by 4ᵈ, since binom(4d,d)≤16ᵈ. The chosen rows take values in [−rp,rp] on C∩T⁻¹C. Its volume is therefore at most (8rp)ᵈ exp(−aH−Σσ ln⁺|σθ|).

Apply the coset count in dimension d and the lower bound for covol(Γ). The result is

    ln|B∩y⁻¹B| ≤ ln|B|−d h(θ)+O(d ln(2d)).

For smaller overlaps the logarithm is already O(d ln(2d)). Combining both cases with the lower bound proves (1). For a sufficiently rich overlap the line slope also realizes the minimum uniquely: two distinct lifts θ,θ′ of y satisfy q≤d ln 2+d h(θ)+d h(θ′), by the finite-place product formula for their nonzero difference. The height estimate above and the richness threshold give a strict contradiction if θ′ has height no greater than θ.

## Counting the rich multipliers

For w=O(q), the number of θ∈K× with d h(θ)≤w is at most exp(2w+O(d ln(2q))). The [denominator-ideal count and archimedean packing](../../solved-conjectures/research/lehmer-mahler-measure/the-exceptional-dilations-of-a-slow-binary-endpoint-law.md#counting-all-exceptional-scalars) is uniform in K: sum over NJ≤exp(w) using ζ_K(1+1/q)≤ζ(1+1/q)ᵈ, then partition each maximum embedding modulus into dyadic intervals and pack the possible elements of J⁻¹. Formula (1) yields the upper in (2).

For the lower bound fix 0<λ<δ and set w=λq. In O_K take all nonzero elements with |σa|≤exp(w/d). Translating a half-sized box and subtracting a point gives at least exp(w−O(d ln(2d))) such elements for large p, since |disc K|≤|disc P|. Each pair ratio a/b has d h(a/b)≤Σσ ln max(|σa|,|σb|)≤w. Both elements are units at 𝔭 since their nonzero norms have modulus at most exp(w)<p.

Any one nonzero product ab has at most exp(o(q)) ordered factorizations in this set. For detail, its ideal has log norm ≤2w. Split its prime factors at norm q^(1/4). At most d q^(1/4) prime ideals have such small norm; their exponents for the first factor have O(q) possibilities each. The larger factors have total multiplicity O(q/ln q) and allow exp(O(q/ln q)) divisor choices. For a fixed ideal the possible generators in the box differ by units. Every log modulus lies in [−w,w] by integrality of the nonzero norm. Distinct unit log vectors modulo torsion have maximum-coordinate separation ≫1/(d ln³(2d)) by Dobrowolski; there are O(d²) roots of unity in K. Thus choosing these vectors costs O(d ln(2q)) in the logarithm. Together these costs are o(q) uniformly for d≤√q. This is the ideal-and-unit counting argument of the same reference.

It follows by Cauchy–Schwarz on multiplicative energy that the ratios have cardinality at least exp(2w−o(q)). They remain distinct at reduction since 2w+d ln 2<q. By (1) they all have overlap ≥|B|p^(−δ) for large p. Taking λ up to δ proves (2).

For y=xᵘ with 0≤u≤t, the minimizing lift is αᵘ. A distinct lift of no greater height violates q≤d ln 2+2uH. Thus its relative overlap loss is uH+O(d ln(2d)), in agreement with the direct time-shift computation. A uniform power saving for xᵗ still requires a positive lower bound for H.
