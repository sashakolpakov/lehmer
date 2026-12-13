# When two prime powers can both have large scattering intensity

Let n=⌈log₂p⌉, h=1/1000 and T=21,000,000,000,000. For a multiplier x let U_j(x) be the probability that two independent fair binary words in 1,x,…,xʲ⁻¹ have the same endpoint. On a density-one set of primes, the following holds for every g of order greater than √p/ln p and every two distinct primes u,v in (C ln⁴(3n),n], with C a sufficiently large absolute constant:

    max(u,v) ≥ n/T  implies  min(Uₙ(gᵘ),Uₙ(gᵛ)) < p^(−1/1000).           (1)

Thus at most one prime in [n/T,n] can produce a collision probability at least p^(−1/1000) for a given g, for all sufficiently large primes in this density-one set. At the multiplier attaining the upper bound in (1), the number of distinct subset sums exceeds p^(1/1000). The same assertion holds for any prescribed upper bound p^{o(1)} on the indices, provided both powered orders are at least (log₂p)².

## A lower bound for the collision entropy at finite width

For a nontorsion algebraic unit β of degree d, put E_j(β)=−ln U_j(β) and interpolate E_j linearly between integer widths, starting at E₀=0. Then

    E_t(β) > (t/1000) ln 2     for every real 0<t≤T.                     (2)

Suppose E_t/t≤h ln 2 for some t>0. Write H=ln M(β), where M is the Mahler measure, and s=√(1−e^(−2H)). The maximum binary atom at integer width j is at most exp(−j I(H)), where I(H)=((1+s)ln(1+s)+(1−s)ln(1−s))/2. Collision probability is a weighted mean of atom probabilities. Hence E_t/t≥I(H)≥s²/2 also after interpolation, with the last inequality following by integrating arctanh(s)≥s. In particular H≤−ln(1−2h ln 2)/2<0.0007. [Maximum-atom inequality and proof](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

Voutier's explicit lower bound for H is (ln ln d/ln d)³/4. On 4≤d≤3,000,000,000 the minimum of this expression occurs at an endpoint, since ln(y)/y has a unique maximum. The endpoint bounds exceed 0.00327 and 0.0007049, respectively. For d=2,3 Voutier’s Corollary 2 gives H>2/(ln(3d))³. Degree one has no nontorsion algebraic units. Thus d>3,000,000,000. [Voutier, theorem and Corollary 2](https://arxiv.org/pdf/1211.3110#page=3)

Independently of H, E_j=j ln 2 through j=d. At j=qd for an integer q≥1, the Fourier integral for U_j is bounded by (4^(−q) binom(2q,q))^d. Indeed each consecutive block of d powers is an integral basis of ℤ[β]. Hölder with exponent q on the q blocks reduces the estimate to the integral of cos^(2q)(πx) over a circle in each independent coordinate. Inducting in q gives

    4^(−q) binom(2q,q) ≤ 1/√(3q+1),

because 4(q+1)²(3q+1)−(2q+1)²(3q+4)=q. Adding an independent digit weakly decreases the collision probability by convolution. Consequently, when d≤t≤7000d and q=⌊t/d⌋,

    E_t/t ≥ ln(3q+1)/(2(q+1)) > (ln 2)/1000.

The sign of the derivative of ln(3q+1)/(q+1) is the sign of 3(q+1)/(3q+1)−ln(3q+1), a strictly decreasing function. The ratio therefore takes its minimum over [1,7000] at an endpoint. The two endpoint values including the factor 1/2 exceed 0.34657 and 0.00071077, respectively, each greater than (ln 2)/1000. Thus every putative witness has t>7000d>T. This proves (2). [Fourier integral for successive power bases](../../solved-conjectures/research/lehmer-mahler-measure/coupling-degree-and-shannon-entropy-in-the-count-of-small-binary-supports.md#an-entropy-inequality-for-one-algebraic-unit)

## Transferring the bound to the two prime powers

If Uₙ(x)≥p^(−h), a dissociated sublist of k sites gives Uₙ(x)≤2^(−k) by convolution with the uniform law on its distinct sums. Hence k≤h log₂p. Taking one lexicographically least representative for each endpoint gives a binary family of shattering dimension at most k, where k is now the maximum dissociated size. A shattered set admits no colliding patterns because replacing a later pattern by an earlier one preserves the endpoint. Sauer's bound now gives |Sₙ(x)|≤∑_{i≤k} binom(n,i)≤2^(n H₂(h)), where H₂ is binary entropy in bits. As H₂(1/1000)<0.012, the support is at most p^(1/50) for sufficiently large p. [Dissociation and the support bound](../../solved-conjectures/research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md#testing-a-largest-native-dissociated-set)

Suppose both collision probabilities are at least p^(−h). Exact partition transfer at the support cutoff 1/50 and the common-unit theorem give nontorsion algebraic labels α_u,α_v and γ=α_uᵛ=α_vᵘ, with relative degrees v,u over ℚ(γ). Splitting the n fair bits at α_u according to their positions modulo v gives v independent coordinates. If n=mv+r their lengths are m and m+1, the latter occurring r times. Equality of endpoints requires equality in every coordinate. The exact partition at gᵘ therefore gives

    −ln Uₙ(gᵘ) = (v−r)E_m(γ)+rE_{m+1}(γ) = v E_{n/v}(γ).

Interchange u and v for gᵛ. Both E_{n/v}(γ)/(n/v) and E_{n/u}(γ)/(n/u) are at most h ln p/n≤h ln 2. By (2) both n/v and n/u must exceed T. This proves (1). The argument uses only the orders of the two powered residues for the lifting hypothesis. [Common unit and its relative degrees](two-and-three-prescribed-prime-powers-at-the-square-root-of-the-word-length.md#a-common-unit-and-the-exact-degrees-of-its-radicals)

For the fair Shannon graph the same estimate applies directly to each terminal cutoff B_z because Shannon entropy dominates collision entropy and the native partition is exact through width n. At h=1/1000 every such B_z satisfies B_z<n/T. [Terminal cutoff, equation (3)](the-components-of-the-power-graph-on-slow-binary-multipliers.md#for-fair-entropy-the-denominators-form-an-initial-segment)

## What survives at unbounded common word widths

Let V(t)=(ln ln t/ln t)³/4 for t sufficiently large. Every nontorsion unit satisfies E_t(β)/t≥(1−o(1))V(t) uniformly as t→∞. For d>t the dissociated power basis gives E_t/t=ln 2. For 4≤d≤t Voutier gives H≥V(t) once t is large, by the same endpoint comparison. Its low-degree corollary covers d=2,3. The maximum-atom inequality gives E_t/t≥(1−exp(−2V(t)))/2=(1−o(1))V(t).

In particular for F=n/max(u,v)→∞ on the density-one set of (1),

    max(−ln Uₙ(gᵘ),−ln Uₙ(gᵛ)) ≥ (1−o(1)) n V(F).                    (3)

If either collision probability is below p^(−1/1000), this follows because V(F)→0. Otherwise both powered residues lift as above. At the input with relative degree max(u,v) the exact product formula gives −ln Uₙ=n E_F(γ)/F. This proves (3) with an error depending only on F apart from the common lower cutoff on p. At u,v near √n the leading lower bound grows like 2n(ln ln n/ln n)³. A fixed positive lower bound on the ratio to n would settle the two-power test.

## The Abel integral and the signed annular moment

For the binary walk v↦xv+B with the zero vertex removed, write S_j for its degree-j scattering matrix coefficient in the all-port unitary completion. At r=exp(−ln n/(2p)), its positive delayed intensity is

    𝒟ₙ(x;r) = ∑_{j≥1} j r^(2j) ‖S_{n+j}‖²_HS.

The critical-radius identity gives 𝒟ₙ(x;r)=p Uₙ(x)−1+o(1) uniformly over the orders in (1). In particular (1) gives min(𝒟ₙ(gᵘ;r),𝒟ₙ(gᵛ;r))<p^(1−h) at the same pairs and sufficiently large primes. [Critical Abel radius, equation (1)](../../solved-conjectures/research/lehmer-mahler-measure/the-critical-abel-radius-of-the-binary-scattering-integral.md)

There is also an annular eigenvalue estimate for the difference walk v↦xv+B−B′ punctured at zero. Assume each powered residue has order >√p. Write ℛ(x) for its eigenvalues outside |λ|=1/2 after removing the Perron eigenvalue, with algebraic multiplicity. The trace defect differs from −∑_{λ∈ℛ(x)}λⁿ by at most p^(−1+o(1)), and lies in [Uₙ(x),n Uₙ(x)]. Hence (1) implies

    min_{x∈{gᵘ,gᵛ}} |∑_{λ∈ℛ(x)} λⁿ| ≤ n p^(−h) + p^(−1+o(1)).          (4)

When F→∞, one replaces p^(−h) on the right of (4) by exp(−(1−o(1))n V(F)) using (3). The positive Abel intensity divided by p obeys the same upper bound at the selected input. The outstanding step is to obtain a fixed power saving for unbounded F, in particular for the first two primes above √n. [Annular moment and trace-defect comparison, equation (3)](../../solved-conjectures/research/lehmer-mahler-measure/which-annulus-of-punctured-resonances-determines-binary-collision-entropy.md#a-finite-bound-for-the-discarded-spectrum)

## The exact worst pair at a fixed common width

Fix an integer F≥2 and take u,v to be the first two primes strictly greater than n/F. Let R_p be the minimum over g of order >√p/ln p of the larger of −ln Uₙ(gᵘ)/n and −ln Uₙ(gᵛ)/n. Let c=(ln 2)/1000. Form the finite set ℬ_F of all nontorsion unit roots of nonzero polynomials of degree <F with coefficients in {−1,0,1}. At primes unramified in the splitting field of this list, fix a Frobenius element σ_p. On a density-one set of primes there is an exact formula, using +∞ for a minimum over the empty set:

    min(c,R_p) =
       min(c, min_{β∈ℬ_F : σ_pβ=β} max_{s∈{u,v}} E_{n/s}(β)/(n/s)).    (5)

The minimum is invariant under conjugating σ_p, since the entropy profile is constant on conjugates. In each dyad there are at most two values of n. The Brun–Titchmarsh bound removes a proportion O_F(1/n) of primes for which u or v divides p−1. For any fixed root β in the finite list, outside density-zero primes every reduction to the prime field has order >√p/ln p. Indeed primes on the dyad violating this divide the product of the nonzero absolute norms of βʲ−1 for j≤√(2X)/ln X. The logarithm of this product is O_F(X/ln²X), and each discarded prime costs at least ln X.

For a fixed root of σ_p let z be its reduction at the chosen place. Omit the finitely many primes where distinct catalogue roots coalesce. Then z belongs to the prime field, and there is a unique g in the multiplicative group with g^(uv)=z, of the same order as z. The v independent lanes at gᵘ have bases z. Reducing from β and adding together the v coordinate sums can only increase their collision probability. This gives −ln Uₙ(gᵘ)≤v E_{n/v}(β), and the bound with u,v interchanged. It gives the upper bound in (5).

For the lower bound it suffices to consider a minimizing g with R_p≤c. At either input its largest dissociated sublist has size ≤n/1000. The same Sauer estimate yields support ≤p^(1/50), including when R_p=c. Both powered inputs therefore lift exactly. A nonzero signed relation of degree <n at the first input gives such a relation at its native label. Group its terms by positions modulo v. Independence over ℚ(γ) forces each coordinate polynomial to vanish at γ, and at least one is nonzero. Its degree is <F since n/v<F. Thus γ belongs to ℬ_F. Its reduction g^(uv) is fixed by Frobenius, hence so is γ at the same place after excluding the finitely many primes of root coalescence. The two lane products at γ give equality of the two individual entropies with the corresponding terms on the right. This proves (5).

Since n/u and n/v tend to F, the limiting distribution of min(c,R_p) over large prime dyads is the distribution of min(c,min_{σβ=β} E_F(β)/F), with σ uniform in the finite Galois group. This follows by continuity on the finite list and Chebotarev. Every fixed common width thus has a finite law expressed by integer binary collision counts and Frobenius classes. Uniformity as F grows remains the issue.
