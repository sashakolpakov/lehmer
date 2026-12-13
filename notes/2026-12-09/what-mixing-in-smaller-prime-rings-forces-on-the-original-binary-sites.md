# What mixing in smaller prime rings forces on the original binary sites

Let α be a nontorsion algebraic unit of degree d. Write b for the largest number of the first n powers whose binary subset sums are distinct, put L=ln(n/d), and let L→∞. There are bounds

    b/d ≥ [15/(56√((5/2)ln 2))−o(1)]√L,                                  (1)
    b/d ≥ [1/√(6 ln 2)−o(1)]√L.                                           (2)

Bound (1) holds for every such unit. Bound (2) assumes that after removing a pure composition all powers preserve the degree. A real conjugate suffices for that assumption. Bound (2) also holds when H=ln M(α) is bounded and exp(√((2/3)L ln 2))/ln ln(5d)→∞. The constants improve the [truncated prime-product bounds](using-only-the-shorter-products-of-prime-directions-in-one-binary-word.md) by factors 15/14 and 2/√3, respectively. Both apply to the actual rank b at a high-order prime with the transfer below.

A different use of the argument, with ordinary fair binary digits, forces slow mixing in many explicit finite quotient rings whenever b/d=o(L/ln L).

## Independent blocks modulo a probe prime

Let B be any monic polynomial of degree k≥1 over 𝔽ℓ, for a prime ℓ, with B(0) nonzero. It may be reducible or have repeated roots. Take W with w≥k independent uniform coefficients in {0,…,r−1}, with 2≤r≤ℓ, and put s=⌊w/k⌋. Write H_Sh for Shannon entropy with natural logarithms. Then

    H_Sh(W mod (ℓ,B)) ≥ k [min(ln ℓ, ln r + ½ ln s)−C]                  (3)

with an absolute C. For s=1, conditioning on the other coefficients already gives k ln r. For s≥2 work in the power basis of the additive group (𝔽ℓ)^k. Each full k-block contributes a product of k independent uniform digits in some basis, since multiplication by T^k is invertible. Write D_r(v)=r⁻¹Σ_{j<r} exp(2πijv/ℓ). Fourier inversion bounds every atom by the average over the dual of the product of the absolute characteristic functions of the s full blocks. Hölder with exponent s, using the bijective changes of dual basis, bounds that average by

    [ℓ⁻¹ Σ_{v∈𝔽ℓ}|D_r(v)|^s]^k ≤ [C(1/ℓ+1/(r√s))]^k.

Put h=dist(v/ℓ,ℤ). At h≤1/(2r), the squared modulus is the mean of cos(2π(j−j′)h) over two uniform digits. The bound 1−cos t≥2t²/π² for |t|≤π and their difference variance (r²−1)/6 give |D_r(v)|≤exp(−cr²h²). Summing the discrete Gaussian gives C(1/ℓ+1/(r√s)). On 1/(2r)≤h≤1/2 the sine formula gives |D_r(v)|≤1/[r sin(π/(2r))]≤1/√2 for r≥2. Parseval gives ℓ⁻¹Σ|D_r(v)|²=1/r, so the remainder is at most 2^(−(s−2)/2)/r. Taking minus the logarithm of the atom bound proves (3).

## Entropy in the tree of power polynomials

Use the [prime-direction construction](dissociated-original-sites-from-several-prime-directions.md). For probes ℓ₁,…,ℓₘ, take γ=α^h of field index e such that products of the chosen primes preserve the degree of γ. Let A be a downward closed family of subsets of [m], V its size, w=Vd, and t_S=∏_{i∈S}ℓᵢ. The monic polynomials F_S(T)=P_(γ^t_S)(T^e) have degree d and are pairwise coprime over ℚ by their different positive root heights. They have unit constant terms. Take one word W of w digits. At a split in coordinate i, hold the previous coordinates fixed. The product B of the factors in the child containing i divides the product in the other child modulo ℓᵢ, by Frobenius and downward closure. Ignore empty children. Each child remainder therefore determines W mod (ℓᵢ,B). Jointly they determine the parent remainder over ℤ. The chain rule gives

    Σ_{S∈A} H_Sh(W mod F_S) ≥ H_Sh(W)+Σ_nodes H_Sh(W mod (ℓᵢ,B)).          (4)

The full parent remainder determines W because its modulus is monic of degree w. At depth i one has k=deg B≤d·2^(m−i). The sum of these degrees over nodes at that depth equals d times the number of leaves containing i. The shared variable uses all w digits even when k is much smaller.

The physical positions for a leaf are h t_S⌊j/e⌋+(j mod e) for 0≤j<w. They fit if (h/e)V max_S t_S≤exp L. The [binary compression inequality](dissociated-original-sites-from-several-prime-directions.md#extracting-ordinary-binary-independence) bounds each leaf entropy by b[ln r+1+ln(w/b)] when b≤w. In proving (1) and (2) we may assume b≤d√L. At a native source b≥d because its first d powers are linearly independent.

## Equal-sized and varying prime probes

For (1) take m large, z=m ln 2, u=3z/4, and r=⌊exp u⌋. Take 2m candidate primes in [exp z,2 exp z]. The [field reduction](dissociated-original-sites-from-several-prime-directions.md#a-field-reduction-for-a-cube-of-distinct-primes) gives m probes with h/e≤(2 exp z)^(2m−1). Use A={S: |S|≤⌊m/2⌋}. Then V≥2^(m−1), so s≥2^(i−1) in (3). The probability that a given i occurs in a uniform retained leaf is 1/2−O(1/√m) by symmetry and the binomial variance. The common entropy in (4), divided by Vd, is consequently at least

    (1/2−o(1)) Σ_{i=1}^m min(z,u+(i−1)ln 2/2)−O(m)
          = (15/32−o(1))m² ln 2.

The integral of min(1,3/4+t/2) for 0≤t≤1 is 15/16. The compression denominator is at most (7/4)m ln 2+O(1). A sufficient width budget is (5/2)m² ln 2+O(m)≤L. Take m=√[L/((5/2)ln 2)]+O(1) rounded down by a suitable constant to obtain (1).

For (2) put u=m ln 2/2 and zᵢ=u+i ln 2/2. Choose distinct primes in [exp zᵢ,1.1 exp zᵢ] and put r=⌊exp u⌋. Let A contain all S with Σ_{i∈S} zᵢ≤(Σᵢzᵢ)/2. Complementation gives V≥2^(m−1). On a uniform leaf in A the mean of Σ_{i∈S} zᵢ is at least (Σᵢzᵢ)/2−O((Σᵢzᵢ²)^(1/2)), by conditioning the fair cube and applying Cauchy–Schwarz. The loss is O(m^(3/2)). At depth i, (3) charges at least k(zᵢ−O(1)). Thus the total charge per Vd is at least (3/8−o(1))m² ln 2. After removal of a pure composition in the power-stable case h/e=1. A sufficient width budget is (3/8)m² ln 2+O(m)≤L. The compression denominator is at most (3/2)m ln 2+O(1). Choosing m=√[8L/(3 ln 2)]+O(1) as above gives (2).

Under the bounded-measure condition exclude primes whose primitive roots of unity occur in ℚ(α). The [abelian relative height estimate](which-prime-directions-preserve-the-degree-of-a-small-rank-source.md#choosing-primes-outside-the-roots-of-unity-of-the-field) bounds the sum of ln(ℓ−1) over such primes by O_H(1+ln ln(5d)). The compositum proof applies to any finite set of distinct primes. The prime number theorem supplies a remaining probe in every indicated interval since exp u/ln ln(5d)→∞. Process each chosen subproduct in increasing order of its primes, so its next prime ℓ never divides vφ(v) for the previous product v. At a first degree drop the full-drop exclusion and the missing-root-of-unity argument apply after removing the maximal pure composition. Thus h/e=1.

For an original prime take n=⌈C ln p⌉, b=b_n(x)=o(n), and ordₚ(x)>K b for the [rank-sensitive lift](how-small-binary-rank-prevents-any-extra-return-at-the-original-prime.md#measuring-the-degree-at-the-given-mark). It supplies this same marked α with d≤3b and H≪_C b/n. The cited projected-lattice estimate permits the modular b in each leaf compression, with an additive error O(w[r² exp(−w₀)+exp(−c exp w₀)]), where w₀≫_C n/b. If b≤d√L then w₀≫_C exp(L)/√L, while w/d and r are exp(O(√L)), so this error is o(d). The possible bound d/b≤3 increases the compression denominator by at most ln 3. This proves (1) and, under its stated conditions, (2) at the original mark.

## Many smaller characteristics with slow binary sums and few periodic vectors

Suppose J=b/d=o(L/ln L), either for the native unit or at an original high-order mark as above. Take any fixed A≥1. There are m asymptotic to (2A+4)ln L/ln 2 distinct primes in [exp z,2 exp z], with

    z = √[J L/ln L],       J=o(z),       mz=o(L).

For each of these primes there is a family of monic moduli of positive degree k, indexed by the nodes of its level. With w=d·2^m and a fresh uniform binary word W of length w, the following statements hold simultaneously.

* At all but o(m) of the levels i≥m/2, a fraction 1−o(1) of the nodes satisfy H_Sh(W mod (ℓᵢ,B))=o(k ln ℓᵢ). The number of independent fair bits used is at least k L^A, and w/(k ln ℓᵢ)→∞.
* At every one of the nodes and for every fixed ε>0, simultaneously for all integers 1≤j≤d exp((1−ε)L), multiplication by T on the finite ring R=𝔽ℓ[T]/B satisfies

      dim ker(T^j−1 : R→R)/k ≤ (ln 2+o(1))/ln ℓ.                         (5)

  Here T denotes multiplication by the residue class of the indeterminate. In particular its order exceeds d exp((1−ε)L) for large L.
* At each low-entropy node there are at least ℓ^((1−o(1))k) linear functionals f:R→𝔽ℓ such that Σ_{j<w} dist(f(T^j)/ℓ,ℤ)²=o(k ln ℓ). Their linear span has dimension (1−o(1))k or greater.

To prove this, use the full cube with m=⌈(2A+4)ln L/ln 2⌉ and r=2. By (1) we have J≫√L, so the probe interval contains more than 2m primes. Apply the unrestricted field reduction to choose m. Its cost times the maximum product is at most (2 exp z)^(3m), and 2^m(2 exp z)^(3m)=exp(o(L)), well inside the physical width exp L. Each level i consists of 2^(i−1) nodes with common degree k_i=d·2^(m−i). Weight levels uniformly and take a uniformly random node within each. Dividing (4) by Vd m/2 and using compression gives

    mean_nodes H_Sh(W mod (ℓ,B))/(k ln ℓ) ≤ C J/z = o(1).                 (6)

Indeed ln(w/b)=O(m) since b≥d/3, and b≤w here. At the original prime the extra compression error divided by d tends to zero by w₀≫_C exp(L)/J and w/d=2^m. By Markov applied first to nodes and then to levels, all but o(m) levels have a 1−o(1) proportion of nodes with normalized entropy o(1). For example one can use the cube root of the right-hand side of (6) as both thresholds. At i≥m/2 one has w/k=2^i≥L^(A+2), while ln ℓ≤z+ln 2=O(L). This proves the first assertion.

For the periodic-vector estimate take the monic integral lift of B given by the corresponding product of leaf polynomials. Each factor has logarithmic Mahler measure (h/e)t_S H, because its roots have absolute height (h/e)t_S H/d. Both the original-prime lift and the [finite native rank density](../../solved-conjectures/research/lehmer-mahler-measure/periodic-dissociated-powers-and-the-mahler-gap.md) give H≪ b/n here. There are k/d factors, so

    ln M(B)/k ≤ exp(o(L)) H/d ≤ exp(−L+o(L))/d.

All roots are nontorsion. Therefore Res(B,T^j−1) is a nonzero integer with log absolute value at most k ln 2+j ln M(B). The determinant is that of T^j−1 on the free integer module ℤ[T]/B. Its reduction has nullity equal to the degree of the gcd of B and T^j−1 modulo ℓ. The determinant is divisible by ℓ to at least that nullity, by integer Smith normal form. This proves (5), uniformly in the stated range. The same argument gives the more general numerator ln||Q||₁+(deg Q)ln M(B)/k for multiplication by any nonzero integer polynomial Q coprime to B over ℚ, where ||Q||₁ is its sum of absolute coefficients.

Finally let H₀ denote the Shannon entropy at a low-entropy node. Its collision probability is at least exp(−H₀). By additive Fourier inversion this probability is the mean over the dual of ∏_{j<w} cos²(π f(T^j)/ℓ). At least exp(−H₀)/2 of the functionals have product ≥exp(−H₀)/2. Since cos²(πt)≤exp(−π²dist(t,ℤ)²), these all satisfy the asserted estimate. Their number gives their span dimension.

At a low-entropy node the dimension conclusion also holds for individual scalar sequences. The dual of R is cyclic as an 𝔽ℓ[T]-module, since the transpose of a companion matrix has the same minimal polynomial of degree k. Its invariant subspaces correspond to divisors of B, so there are at most 2^k of them (factor B into prime powers and use a+1≤2^a). At most 2^k ℓ^(k−j) characters therefore have a cyclic span of dimension ≤k−j. Taking j=⌈(H₀+k ln 2+ln 4)/ln ℓ⌉ leaves at least ℓ^k exp(−H₀)/4 of the small-energy characters with cyclic span of dimension (1−o(1))k. Each such character yields its own scalar sequence of that recurrence degree, since 1 is cyclic for multiplication by T.

There is a simultaneous restriction on all small-degree irreducible constituents, including their primary multiplicities. For 0<τ<2 fixed take f=⌊√[(2−τ)L/ln ℓ]⌋−1 and j=ℓ^⌈log_ℓ k⌉∏_{a≤f, a≥1}(ℓ^a−1). Then ln j≤ln k+[1+f(f+1)/2]ln ℓ≤ln d+(1−τ/4)L for large L. Every irreducible factor of B of degree at most f divides T^j−1 with its full multiplicity in B, since its nonzero roots have orders dividing some ℓ^a−1 and the leading ℓ-power covers all multiplicities. By (5) the sum of the dimensions of all these primary components is at most k(ln 2+o(1))/ln ℓ. Here f→∞ since z=o(L).

Consequently a proof that a positive fraction of these late levels and nodes attain a positive fraction of the possible entropy would strengthen the original rank lower bound to b ≫ d L/ln L in this regime. The result (5) already excludes a large subspace of any given short period, even for the slow nodes. A positive uniform bound for b/n remains open.

## A slow example satisfying all the short-period dimension tests

Large multiplicative order and (5) can coexist with slow mixing for cyclic operators over prime fields. Here is an explicit family testing how much the order information alone gives. Take a real parameter L→∞, any z with ln L=o(z) and z≤L, a prime ℓ∈[exp z,2 exp z], D=⌈L²⌉ and P₀=exp(L²). Choose D distinct primes q in [P₀,2P₀] and define

    B(T) = ∏_q Φ_q(T) mod ℓ,        k = Σ_q(q−1),        w=⌈k L^A⌉

for any fixed A>1. Here Φ_q is the q-th cyclotomic polynomial. The factors are squarefree and coprime over 𝔽ℓ. For every j≤k exp L at most one q divides j since k exp L<P₀². The kernel of T^j−1 has dimension exactly Σ_{q|j}(q−1), since the roots in each factor have exact order q. Its fraction is at most O(1/D)=o(1/ln ℓ), simultaneously for all such j.

In each factor, reduce first modulo T^q−1. Every residue class of exponents modulo q contributes one integer between 0 and ⌈w/q⌉. Consequently even the log of the full binary support in the product algebra is at most

    Σ_q q ln(1+⌈w/q⌉) = O_A(k ln L) = o(k ln ℓ).

This persists for every binary distribution at that width. Distinct large periods on different summands allow the whole walk to retain very low entropy while each individual power fixes very few vectors. The integral lifts used in (4) have nontorsion roots, extra coprimality tests, and simultaneous restrictions across the probe primes. The example just described realizes the periodic-vector estimates and the mixing delay, without those additional arithmetic hypotheses.

## A common integral matrix at every auxiliary modulus for any sublinear rank

There is a complementary conclusion with no restriction on b/d beyond b=o(n). It uses just the marked unit α, of degree d and native rank at most 3b at width n. For a native input take α itself. Let β=b/n, J=b/d, and fix any auxiliary integer modulus q≥2. In R_q=(ℤ/qℤ)[T]/Pα the original fair binary word W of length n has

    ln |supp W| ≤ C b ln(e/β),      |R_q|=q^d.                              (7)

Indeed all equalities at α survive reduction; apply binary Sauer compression to its native rank. The same companion matrix acts at every q. Choose v=√[ln(e/β)/β]. Uniformly for all integers q with Jv≤ln q≤2Jv,

    ln |supp W|/(d ln q) = O(√[β ln(e/β)]),
    (d ln q)/n = O(√[β ln(e/β)]).

Thus the word has much smaller log support than the log size of the new ring, and has taken far more steps than that log size. In the prime-field formulation every such auxiliary ring has cardinality p^o(1) as β→0. This deduction holds for every sublinear-rank sequence, including b/d much larger than L/ln L. Equation (6) exploits smaller probe characteristics in its narrower range.

For every prime q in this interval, multiplication by T has order at least c n v. In fact on R_q, simultaneously for each j≥1,

    dim ker(T^j−1)/d ≤ [ln 2+j H/d]/ln q,        H=ln M(α)≪ b/n.            (8)

This follows from the same nonzero determinant. In particular for all j≤n, the fixed subspace has dimension O(d/v), with constants also allowing J≥1/3 at a marked prime. For composite q the order bound still holds: if T^j−1 is identically zero modulo q then every entry of its integer matrix is divisible by q, hence q^d divides its determinant. These statements apply to all q in the interval at once.

One may fix residue characteristic two for all the tests. Take q=2^s in the interval. At modulus 2 the first d digits are exactly uniform since 1,T,…,T^(d−1) form a basis. Write H_h for the Shannon entropy of W modulo 2^h with H_0=0. Each difference H_h−H_(h−1) is the conditional entropy of the next d binary digits given the previous residue, and lies in [0,d ln 2]. From (7) their sum is o(s d). Hence at all but o(s) layers this conditional entropy is o(d). Moreover these same levels have conditional entropy o(d) for every subword obtained by deleting any sites. Indeed for independent X,Y in the finer quotient and the reduction π to the coarser one, H(X+Y | π(X+Y))≥H(X+Y | π(X+Y),Y)=H(X | πX). Adding the independent deleted digits can only increase that conditional entropy. The first layer stays uniform whenever the retained sites include a whole block of d consecutive powers.

In fact put η=√[β ln(e/β)]. For any integer K→∞ with Kη→0 and K≤s/2, all but o(s) starting levels h in [0,s−K] satisfy H_(h+K)−H_h=o(d), also simultaneously for every subword. Summing the block increments over h counts each single-level gain at most K times, so their average divided by d is O(Kη). This leaves arbitrarily long consecutive stretches of higher digits with total conditional entropy o(d); one choice is K=⌊η^(−1/2)⌋.

At any integer modulus q, Smith normal form improves the order test to a cardinality estimate for the periodic subgroup. For every j≥1,

    |ker(T^j−1 on R_q)| divides |Res(Pα,T^j−1)| ≤ exp(d ln 2+jH).

For pairwise coprime moduli the product of the kernel cardinalities divides the same integer, by the Chinese remainder theorem. Thus, for any fixed j, the total loss across different primes is bounded by a single log determinant. This estimate also applies at every one of the dyadic levels in the preceding paragraph.

## A stronger obstruction from testing every multiple of a period

For a monic integral B of degree k with exclusively nontorsion nonzero roots, let h=ln M(B)/k and let K be the kernel cardinality of T^j−1 on (ℤ/qℤ)[T]/B, for any q≥2 and j≥1. Then at every integer m≥2,

    ln K / k ≤ ln m/(m−1) + (m+1) j h/3.                                  (9)

In particular if 0<jh≤1/2 this is O(√[jh ln(e/(jh))]) by taking m of order √[ln(e/(jh))/(jh)]. For a prime q divide by ln q to get a bound on the fraction of dimensions fixed. For multiple coprime q the same bound holds with ln K replaced by the sum of the logarithms of their kernel sizes.

Indeed every vector fixed at time j remains fixed at time vj for every positive v, so K divides |Res(B,T^(vj)−1)|. Multiply these inequalities with weights m−v for v=1,…,m−1. If |y|=1, the Vandermonde determinant of the m points 1,y,…,y^(m−1) has magnitude at most m^(m/2) by Hadamard's inequality. The product of its pair differences has magnitude ∏_{v<m, v≥1}|1−y^v|^(m−v). The same bound holds in the unit disk by the maximum modulus principle applied to the latter polynomial. Outside the disk use y⁻¹ and extract the factor |y|^[m(m²−1)/6]. Multiply this bound over y=α^j for the roots α of B, then divide by k m(m−1)/2. This gives (9). It uses the auxiliary-polynomial technique of [Silverman](https://doi.org/10.5802/jtnb.820) in the finite cyclic module, including its primary multiplicities. [Pooled residue orders in a number field](../../solved-conjectures/research/lehmer-mahler-measure/a-mahler-lower-bound-from-pooled-signed-residue-orders.md)

On every node of (6), h≤exp(−L+o(L))/d. Thus, simultaneously for every fixed 0≤a<1 and all 1≤j≤d exp(aL+o(L)), the fixed proportion at that prime is at most

    exp[−(1−a)L/2+o(L)] / ln ℓ.                                            (10)

In particular at every j≤w poly(L) the exponent is −L/2+o(L), since w/d is polynomial in L. The example with D=⌈L²⌉ prime periods above fails (10): one of its lags fixes a fraction comparable to 1/D, whereas (10) at all lags through k bounds that fraction exponentially in L. More generally such a decomposition into exp(o(L)) summands each with period ≤w poly(L) cannot supply a positive fraction of the actual node dimension.

Fix any 0<c<2. All primary components in residue degrees at most ⌊√[cL/ln ℓ]⌋−1 are killed by T^j−1 at the common time constructed after (6), with j≤d exp[(c/2+o(1))L]. Their combined dimension fraction is therefore at most exp[−(1/2−c/4)L+o(L)]/ln ℓ. This leaves almost all of the slow walk's dimension in large residue degrees, even when its modulus has repeated factors.

## A degree-by-degree bound for the marked polynomial itself

Let B be monic integral of degree k with unit constant coefficient and no torsion roots. Put H_B=ln M(B). For a prime ℓ write δ_s for the fraction of its degree contributed by all irreducible factors of degree exactly s modulo ℓ, counting all primary multiplicities. Then, with an absolute C,

    A_s = H_B ℓ^(s+1)/(s ln ℓ),
    δ_s ≤ C A_s ln(e/A_s)/ln ℓ                      whenever 0<A_s≤1/8.   (11)

The multiplicities themselves shorten the period one needs to test. If δ_s>0 then the maximum multiplicity a of a factor in this group is at most δ_s k/s. Take j=(ℓ^s−1)ℓ^ceil(log_ℓ a). All of its primary components are fixed at j, and j≤δ_s k ℓ^(s+1)/s. Apply (9) with q=ℓ. Its left side is at least δ_s ln ℓ; the second term on the right is at most δ_s ln ℓ·(m+1)A_s/3. Choose m=⌊1/(2A_s)⌋≥4. This absorbs at least half of the left side and gives (11). For self-reciprocal irreducibles of even degree s one may use ℓ^(s/2)+1 in place of ℓ^s−1 when forming j. Indeed inversion is Frobenius to the power s/2 on their roots.

For each fixed prime ℓ, fixed 0<c<1, and H_B→0 this gives the degree-uniform bound

    Σ_{s≤c log_ℓ(1/H_B)} δ_s ≤ C_(c,ℓ) H_B^(1−c).                        (12)

For fixed s one also has δ_s=O_(ℓ,s)(H_B ln(e/H_B)). To sum (11), put F=⌊c log_ℓ(1/H_B)⌋. For s≤F/2 the total is O_(c,ℓ)(H_B^(1−c/2)(1+ln(1/H_B))²). For F/2<s≤F the quotient ln(e/A_s)/s stays bounded in terms of c and ℓ. Summing the geometric series H_B Σ_{s≤F}ℓ^s proves (12). The reasoning works with any sufficiently small upper bound on H_B in its place by monotonicity of A ln(e/A) on (0,1).

For the actual high-order mark with β=b/n→0, the marked irreducible P has H≤Cβ. In particular, including all repeated factors,

    deg of the part of P mod 2 in degrees ≤ ½ log₂(1/β)
                 ≤ C′ √β · deg P.                                        (13)

To see this apply (11) with Cβ in place of H and split the sum at half of the displayed degree cutoff as in (12). This applies to every sublinear-rank mark, including those beyond the hypotheses of (6). The older [ramification-weighted order estimate](../../solved-conjectures/research/lehmer-mahler-measure/ramification-weighted-residue-orders.md) proves qualitative vanishing for bounded residue degrees. Here the cutoff grows with the rank loss and (13) estimates the actual polynomial over the prime field without an index condition on its power basis.

At the auxiliary nodes of (6) we have H_B≤exp(−L+o(L)) since k/d is polynomial in L. For each fixed c<1, (11) summed over s≤cL/ln ℓ bounds the combined primary fraction by exp[−(1−c)L+o(L)]/ln ℓ. Indeed ℓ=exp(o(L)), A_s≤exp[−(1−c)L+o(L)] throughout, and both the number of degrees and the logarithmic loss are exp(o(L)). These strips of residue degrees may be considered individually; they require no common period across different degrees.

One can keep the logarithmic endpoint in (12). For every ℓ≥2, whenever A_f≤1/8,

    Σ_{s≤f} δ_s ≤ C A_f ln(e/A_f)/ln ℓ.                                   (14)

Indeed A_(s−1)/A_s=s/[ℓ(s−1)] is at most 3/4 when s≥3 and at most one at s=2. Sum (11) downwards using the monotonicity of a ln(e/a) and a geometric series with linearly increasing log factors. For fixed ℓ, at f=⌊log_ℓ(1/H_B)⌋ the resulting bound is O_ℓ(ln ln(1/H_B)/ln(1/H_B)). For every fixed 0<δ<1, taking

    f = ⌊log_ℓ(1/H_B)+log_ℓ ln(1/H_B)−C_(δ,ℓ)⌋

makes the right-hand side of (14) less than δ for sufficiently large C_(δ,ℓ) and small H_B. This gives a lower bound on each fixed quantile of modular factor degrees with respect to degree counted with multiplicity. Equivalently if a fraction at least δ of the degree is supplied by factors of degrees at most f≥1 at the fixed prime ℓ, then H_B≥c_(δ,ℓ) f ℓ^(−f). These inequalities apply directly to β at the original mark by H≤Cβ. For example, if the marked minimal polynomial is considered modulo two, the fraction in degrees ≤⌊log₂(1/β)⌋ tends to zero at the rate O(ln ln(1/β)/ln(1/β)). All these statements concern factor degrees over the residue field and require no power-basis index assumption.
