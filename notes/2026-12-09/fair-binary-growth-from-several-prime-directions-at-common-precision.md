# Fair binary growth from several prime directions at common precision

Let α be a nontorsion algebraic unit of degree d. For a finite set J of power sites let H_J and E_J denote the Shannon and collision entropies of the endpoint with independent fair bits. Write H_n,E_n for the first n consecutive sites and L=ln(n/d). Uniformly as L→∞,

    E_n(α) ≫ d L^{3/2}/√ln L,
    E_J(α) ≫ (|J|/n) d L^{3/2}/√ln L   for every J⊂{0,…,n−1}.          (1)

All constants are absolute. This strengthens the one-direction common-precision estimate of order dL ln L for the actual fair collision entropy. It does not give an absolute positive entropy rate when n/d tends to infinity. [One-direction precision](common-precision-layers-of-congruent-power-relations.md) · [Support version for one direction](how-much-of-each-common-precision-layer-an-original-binary-support-fills.md) · [Squarefree prime-direction cube](dissociated-original-sites-from-several-prime-directions.md)

## Preserving a grid of powers with repeated prime factors

For any m≥1 and A≥1 choose 2m distinct odd primes in [u,2u], for an integer u≥3. There are m of them, a positive integer s, β=α^s and e=[ℚ(α):ℚ(β)] such that

    s/e ≤ (2u)^{2mA},         ℚ(β^v)=ℚ(β) whenever v divides Π ℓ^A     (2)

over the chosen primes. Here repeated factors are allowed.

First remove the maximal pure composition P_α(T)=Q(T^a), replacing α by γ=α^a. The degree falls by a, so this incurs no cost in the exponent divided by the degree loss. Its minimal polynomial admits no further pure composition. Write E=ℚ(γ). For every positive v, E/ℚ(γ^v) is then abelian Galois. Indeed put F=ℚ(γ^v) and consider F(μ_v,γ)/F(μ_v). Its Galois group acts by a subgroup of μ_v multiplying γ. If this subgroup has order g>1, all μ_g multiples of γ are conjugates over ℚ. The same holds for each absolute conjugate, so the minimal polynomial has only powers divisible by g, a contradiction. Thus E lies in the abelian extension F(μ_v)/F.

Suppose v is a product, with multiplicities, of the probes, ℚ(γ^v)=E and powering next by a probe ℓ lowers the degree, with F=ℚ(γ^{vℓ}) and t=[E:F]. Then 1<t≤ℓ. We show t<ℓ, including when ℓ already divides v. Otherwise E/F is cyclic of order ℓ. Let σ generate it and ξ=σγ/γ, a (vℓ)-th root of unity in E. On each prime-power component of ξ away from ℓ, σ acts trivially: the action order divides both ℓ and φ(q^b), which are coprime for distinct odd probes in this dyad. On its ℓ-primary component the action is raising to some c≡1 modulo ℓ whenever the component is nontrivial. The product ξ·σξ···σ^{ℓ−1}ξ is one. Thus each component away from ℓ is trivial. On the remaining component, 1+c+⋯+c^{ℓ−1} has ℓ-adic valuation one, since writing c=1+ℓb gives the sum congruent to ℓ modulo ℓ² for odd ℓ. Hence ξ has order ℓ (it cannot be trivial), and σ fixes it. The conjugates σⁱγ form the whole μ_ℓ rotation of γ, contradicting the removed pure composition. This proves t<ℓ.

Writing z=γ^v and y=z^ℓ∈F, we have N_{E/F}(z)^ℓ=y^t. Since ℓ and t are coprime, y is an ℓ-th power in F. Therefore z is an F-element times a primitive ℓ-th root and F has no primitive ℓ-th root, since otherwise z∈F.

Now choose a maximal subset B among the 2m probes such that v=Π_{q∈B}q^A preserves E. If |B|≥m, use any m of them on γ. Otherwise choose m probes C outside B. For each ℓ∈C there is a first degree drop in γ^v,γ^{vℓ},…,γ^{vℓ^A}. The preceding argument applies immediately before this drop, so the field after it lacks a primitive ℓ-th root. Raising γ to vΠ_{ℓ∈C}ℓ^A gives a field contained in all these fields. Remove any maximal pure composition once more to get β; its field still lacks these roots of unity. Since ℚ(β)/ℚ(β^w) is Galois for every w, every relative conjugate of β belongs to ℚ(β). For w supported on C its ratio to β is a w-th root of unity and therefore equals one. This proves (2), with the only charged exponent at most (2u)^{2mA}.

## One fair word fills the required finite quotients

For a monic integral unit polynomial D(T) of degree v, reduction modulo (R,D), R≥2, gives the additive group (ℤ/R)^v. Each v consecutive power sites give a basis. Suppose W has at least R² consecutive complete blocks of length v with independent fair coefficients. Then

    H(W mod (R,D)) ≥ v(ln R−ln 2).                                       (3)

Discard any surplus sites, which can only increase the entropy when restored. On the dual finite module the return probability is the average of a product of the squared Fourier transforms of the blocks. Hölder over the B blocks bounds it by (R⁻¹ Σ_{a mod R} cos^{2B}(πa/R))^v, since each block is a basis. For B≥R² the sum is at most 1+2Σ_{j≥1}e^(−4j²)<2, by sin(πa/R)≥2 dist(a/R,ℤ). Shannon entropy dominates the negative logarithm of return probability. All quotients to which (3) applies can use the same independent fair word.

For m sufficiently large choose u≈C m ln(2m) so that the prime number theorem supplies 2m odd primes in [u,2u]. Put k=8m, A=m+k, h=2m. Apply (2). The k^m leaves indexed by (i₁,…,i_m)∈{0,…,k−1}^m have exponents t=Π_{j=1}^m ℓⱼ^{m+iⱼ}. Associate F_t=P_{β^t}(T^e), of degree d. These polynomials are monic integral units and pairwise coprime since their roots have distinct positive absolute Weil heights t h_Weil(β)/e. Along axis ℓ, all leaf polynomials with the other indices fixed are congruent modulo q_ℓ=ℓ^{m+1}. To see this for each elementary symmetric coefficient, sum the (ℓ^a)-th powers of the products of a fixed number of conjugates of the power with its ℓ-part removed. These products form an integral Galois-invariant multiset. For any such multiset the power sums satisfy p_{ℓ^{a+1}}≡p_{ℓ^a} mod ℓ^{a+1}. Indeed they are traces of an integral companion matrix to its monic product polynomial, and the closed index paths for the trace at length ℓ^a partition into cyclic rotations. A primitive cyclic pattern of length ℓ^j, j≤a, of integral weight z contributes ℓ^j(z^{ℓ^{a+1−j}}−z^{ℓ^{a−j}}) to the difference, divisible by ℓ^{a+1} by Fermat and successive powering. New primitive patterns have size ℓ^{a+1}. Field preservation in (2) ensures the conjugates in these symmetric coefficients occur with exactly their original multiplicities. Substitution of T^e preserves the congruences.

Arrange the leaves as a k-ary tree by fixing successive coordinates. A node polynomial is the product of its leaf polynomials. Its k child polynomials D₁,…,Dₖ are pairwise coprime of the same degree v and pairwise congruent modulo the q=q_ℓ for the new axis, by matching leaves. At any node put Y_i=W mod D_i and Y=W mod ΠD_i. For I=(q,D₁), let J_j=W mod I^j. Any j child variables determine J_j by monicity and coprimality; the full tuple is equivalent to Y. The conditional subset entropy calculation for the [nested precision layers](common-precision-layers-of-congruent-power-relations.md#common-variables-of-all-subsets), keeping the full joint entropy in its final term, gives

    (1/k) Σ H(Y_i) ≥ H(Y)/k + Σ_{j<k} H(J_j)/[j(j+1)].                 (4)

Indeed for the average conditional entropy per child over j-subsets, conditioning on J_{j−1} instead of J_j adds H(J_j|J_{j−1})/j. Deleting one child at a time decreases these per-child averages as j increases. Stop with the full joint entropy conditional on J_{k−1}, and sum by parts.

Use a fair word W of length w=k^m d R_*² where R_*=(2u)^{(m+1)h}. At a node let R=q^h≤R_*. Its degree kv divides k^m d, so (3) applies in G=ℤ[T]/(R,D₁^k) and gives entropy deficit at most kv ln 2. For j≥h one has I^j⊂(R,D₁^{j−h+1}) by the exponents of its generators. Thus J_j reads a quotient of G of size R^{(j−h+1)v}. The entropy deficit of a quotient cannot exceed that of G since its fibers have equal size. In particular, for k/2≤j<k,

    H(J_j) ≥ (j−h+1)v ln R − kv ln 2 ≥ (k/8)v ln R

for all sufficiently large m. Hence (4) gains at least c v ln R per child above H(Y)/k, with absolute c>0. At each level the degrees of the children sum to k^m d and ln R≥(m+1)h ln u. Adding the inequalities level by level cancels all intermediate entropies and gives

    k^{−m} Σ_leaves H(W mod F_t) ≫ d m³ ln u.                            (5)

Each separate leaf is the honest fair binary sum on the sites st⌊i/e⌋+(i mod e), 0≤i<w, since the first e powers of α are linearly independent over ℚ(β^t)=ℚ(β). These sites are distinct, and their largest index is less than (s/e)t w because e divides d and s≥e. The sufficient physical budget is therefore

    n/d ≥ (2u)^{3mA} k^m (2u)^{2(m+1)h},

whose logarithm is O(m² ln(2m)). Taking m=floor(c₀√(L/ln L)) for small absolute c₀ makes every leaf fit. Restoring the remaining independent fair sites on [0,n) increases Shannon entropy, so (5) gives H_n≫d L^{3/2}/√ln L. For independent fair bits in any abelian group H≤2E by the [information-content inequality at −1](concentration-and-decoding-for-two-geometrically-shifted-binary-words.md). This proves the full-window assertion of (1).

Finally Shannon entropy of the sum of independent variables is a monotone submodular function of the site set, by data processing for the marginal increment. Hence its fractional covering inequality on the 2n−1 translates of J intersecting [0,n) gives |J| H_n≤(2n−1)H_J. Intersections have entropy at most H_J since multiplying by any nonzero power and restoring deleted independent sites preserve or increase entropy, respectively. Using H_J≤2E_J proves the masked assertion.

## Original prime degree ceiling

At n=ceil(log₂p) and ordₚ(x)>√p let E be the original fair collision exponent and v=E/n→0. On the full plateau determined by the [all-prime inverse](../../solved-conjectures/research/lehmer-mahler-measure/what-many-simultaneous-power-relations-cost-in-one-binary-word.md), each nontorsion irreducible factor of degree d then satisfies

    d ≪ E √ln ln(1/v) / [ln(1/v)]^{3/2}.                               (6)

Indeed its native collision exponent is bounded above by the plateau exponent E+o(E) at the original width. The same inverse gives d=O(E), so ln(n/d)≥ln(1/v)−O(1). Apply (1) at that degree. A marked nontorsion factor exists since every cyclotomic factor of degree O(E) has order O(n²). All observations in (6) are from the one prime word.
