# How many binary digits may be prescribed at the first covering time?

Let S_T(x) be the subset sums of 1,x,…,x^(T−1) modulo p, and let τ(x) be the first T with S_T(x)=𝔽_p. On X<p≤2X write Q=ln X, D=⌈√(2Q)⌉, and η=(D+1)ln(2Q)/Q. Use the prime-field reductions x of nontorsion unit roots of factors P of nonzero signed polynomials of degree at most D with nonzero constant term. Put H=ln M(P). All results concern H sufficiently small, with the stated limits along H→0. A single common set omitting O(X/Q³) primes per dyad works in the estimates below.

For a mask J of free sites, write μ_J for the endpoint law with independent fair bits on J. A fixed assignment on all other sites translates this law. Below, pointwise mixing means max_z |p μ_J(z)−1|≤p⁻² for sufficiently large p. This implies actual covering of every target for every assignment.

## Arbitrarily chosen sites

For every sufficiently small erasure fraction 0≤a≤a₀ put b=max(a,H). Set

    T = ⌈(1+C[η+b ln(2/b)]) Q/H⌉.                                       (1)

Here C is absolute. After prescribing any ⌊aT⌋ digits at any values, the remaining word has pointwise mixing. This holds simultaneously for all a and all choices of sites, including choices depending on the prime and multiplier. In particular, for a=o(1), the least width allowing all those assignments to represent every target is (1+o(1))Q/H.

For a nonzero frequency ℓ put A_T(ℓ)=π²∑_{i<T}‖ℓxⁱ/p‖², where the distance is to the nearest integer. The character-packing proof bounds the number of triples (p,x,ℓ) per host with A_t(ℓ)≤s t by

    (d/H)^d exp(max(2Q,Ht)−Γt),     Γ=γ−v(s+π²H),
    γ=k⁻¹ ln(D_σ/D_{σ exp(−kH)}),  D_z=∑_{m∈ℤ}exp(−m²/(2z²)),
    k nearest to 1/(2H),            σ²=vk/2,                            (2)

using degree d=deg P. Choose a dyadic number b′∈[b,2b] and s=20b′, v=C₁ H ln(2/b′). Poisson summation gives γ≥H(1−O((b′)²)) and Γ≥H(1−C₂b′ ln(2/b′)). Take t=⌈(1+C₃[η+b′ ln(2/b′)])Q/H⌉ below 2Q/H. With large C₃ the exponent pays for all D3^(D+1) hosts, their (d/H)^d factors, the O(ln(2+D)) dyadic bins per host and a Q³ divisor. Here 1/H≪ln³(2+D) by Dobrowolski. Outside O(X/Q³) primes every nonzero frequency has A_t(ℓ)>20b′t. Choose C in (1) to ensure t≤T≤2t, decreasing a₀ and the upper cutoff on H if needed. Deleting any ⌊aT⌋ sites from the first T removes at most π²aT/4 energy even if all deletions lie in the first t. The energy remaining on J is at least (20−π²/2)b′t≥10Q. Each |μ̂_J(ℓ)|² is a product of squared cosines bounded by exp(−A_J(ℓ)). Summing their square roots over the fewer than p nonzero frequencies gives the asserted pointwise estimate. [Separated prime characters and the tilt in (2)](how-the-near-one-resonance-count-recovers-the-marked-mahler-measure.md)

For the lower bound even with no prescriptions, |S_j(x)|≤(Cj)^d exp(Hj) for j≥1 from the archimedean box at the marked unit. Thus τ(x)≥(1−O(η))Q/H. One may set the first ⌊aT⌋ digits to zero, so full coverage under all assignments also requires H(T−⌊aT⌋)≥(1−O(η))Q whenever T=O(Q/H). [Native support box and its uniform degree cost](../../solved-conjectures/research/lehmer-mahler-measure/the-scaled-punctured-spectrum-in-the-small-measure-limit.md#return-probabilities-on-the-two-sides-of-saturation)

## Sharp threshold for deletions in intervals

Fix 0≤a<1/2. Let k=k(X)≥1 with k=o(Q/ln ln(3Q)). Let τ_{a,k}(x) be the first width at which every target is representable after fixing arbitrary values on any union of at most k intervals of positions, of total size at most ⌊aT⌋. Along the same small-measure regime,

    τ_{a,k}(x) = (1+o(1)) ln p / ((1−a)H).                              (3)

At the upper width the surviving fair word also has pointwise mixing. In particular, deleting one initial interval is asymptotically as costly for covering as choosing all k intervals after seeing p and x.

More generally, at each host prescribe a family of masks across lengths T≤2Q/H before choosing the prime of the dyad. For this general assertion the exceptional set may depend on the prescribed families. It is common to all masks within them. Let B be an upper bound for the logarithm of the number of masks in this family, uniformly across the hosts. For J in the family with m free sites, pointwise mixing holds as soon as

    Hm ≥ Q+C[Q H ln(2/H)+(D+1)ln(2Q)+B].                                (4)

The native Haar estimate for any finite mask gives ∫ exp(−v A_J) ≤ exp(−mγ) with γ from (2). To see this with arbitrary v, group the sites modulo ke, where e=[ℚ(α):ℚ(α^(ke))] is obtained by the stabilizing power-field iteration. Hölder in k groups leaves independent phase coordinates in each family of e progressions. The one-progression reflected-Gaussian estimate with σ²=vk/2 gives an integrated factor at most (D_{σ exp(−kH)}/D_σ) per occupied position before taking the kth root. [Arbitrary occupied positions and the Gaussian pivot estimate](../../solved-conjectures/research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression)

Use the disjoint trace-coordinate boxes of (2), controlling the phase change by H on all T sites. Their volume costs exp(−max(2Q,HT))(H/d)^d. On the m occupied sites, a translate about A_J≤s m has A_J≤(s+π²H)m throughout the box. The exceptional triple count per mask is at most (d/H)^d exp(2Q−Γ m). With s=10H and v=C₁H ln(2/H), Γ≥H(1−C₂H ln(2/H)). Since Hm≤HT≤2Q, (4) pays for the loss in Γ, the degree costs, all the hosts, all exp(B) masks and the desired dyadic exceptional set. Then A_J>10Hm≥10Q and Fourier inversion gives pointwise mixing as before.

For (3) prescribe all choices of T and up to k deleted intervals. With W an integer upper bound O(Q ln³(2+D)) for 2Q/H, these masks have log count B=O(ln(2W)+k ln(eW/k))=o(Q). Indeed a set of intervals is determined by at most 2k transition positions among W+1, and k ln(eQ/k)=o(Q) while k ln ln(3Q)=o(Q). Choose T by dividing the right side of (4) by (1−a)H and rounding upward. As H→0, η→0 and B=o(Q), the condition a<1/2 gives HT<2Q eventually. Every admissible deletion leaves at least (1−a)T free sites. Deleting one initial interval attains the lower bound proved above and completes (3).

## Counting completions of one congruence and recovering a disk count

The same threshold (3) holds if the only required target is 1/2 modulo p, with no repeated digits. Fix the last ⌊aT⌋ digits to zero. For the remaining J=T−⌊aT⌋ positions a successful word would give a polynomial W of degree <J with coefficients in {0,1} such that p divides the norm of 2W(α)−1. This algebraic integer is nonzero because 1/2 is not an algebraic integer. Its absolute norm is at most (2J+1)^d exp(H(J−1)), so J≥(1−O(η))Q/H whenever T=O(Q/H). At the upper width in (3), with any allowed assignment on a position set I, the number of completions to this target, or to any other target, is

    (1+O(p⁻²)) 2^(T−|I|)/p.                                             (5)

This follows by Fourier inversion on the translated law of the free bits. It also applies with the arbitrary prescribed sets at width (1). [Single-target norm bound](../../solved-conjectures/research/lehmer-mahler-measure/a-single-rational-target-for-the-mahler-gap.md#the-worst-cost-exponent-at-a-prescribed-width)

Write N_x(r) for the number of non-Perron eigenvalues within distance r of one for the punctured affine difference walk. For any sequence in the small-measure regime and H=o(r), r→0, the disk-count law and (3) give

    N_x(r) ∼ r τ(x)/π ∼ r(1−a) τ_{a,k}(x)/π.                            (6)

One can replace τ_{a,k} by the threshold for 1/2 alone. Both statistics can be measured in the finite group. A uniform O(ln p) upper bound on the first covering time for the retained prime-field prefix test would imply Lehmer: any vanishing-measure sequence has diagonal prime reductions with τ(x)/ln p→∞ by the norm bound. Under Lehmer the known fixed-slope Fourier contraction at width O((ln p)/H) for every retained mark gives τ(x)=O(ln p) by concatenating a fixed number of blocks. The unresolved factor is 1/H. [Disk count at variable radii](how-the-near-one-resonance-count-recovers-the-marked-mahler-measure.md) · [Uniform contraction for prefix marks](../../solved-conjectures/research/lehmer-mahler-measure/when-a-fixed-algebraic-unit-forces-logarithmically-many-punctured-eigenvalues.md#one-common-prime-set-for-growing-prefixes)
