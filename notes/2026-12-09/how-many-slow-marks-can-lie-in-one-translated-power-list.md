# How many slow marks can lie in one translated power list

Fix C>0. For X<p≤2X use n=⌈C ln p⌉ and N=⌈C ln X⌉. Prescribe a binary dissociated rank bound B with h=B/N→0. A selected position in a list c g^i, 0≤i<L, is one where the n-site binary rank of c g^i is at most B and its multiplicative order exceeds K B, with the absolute cutoff of the marked-source theorem. The orders of different selected positions can differ. Write

    D=C₁ B/√ln(1/h),    D₀=exp(c₁ h^(−1/3)ln(1/h)),    U=⌊D/D₀⌋.

The constants may depend on C, with C₁ sufficiently large and c₁ sufficiently small. If U<1 the selected set is empty on all sufficiently large dyads. Assume U≥1 below. There is V_X=X^(1/3−o(1)) such that, outside o(X/ln X) primes on each dyad, all lists with c,g∈𝔽ₚ× and L≤V_X satisfy the following bounds simultaneously. Both c and g can be chosen after the prime. Write q=ordₚ(g).

* When q>LU and L≤n^A for any fixed A, there are n^o(1) selected positions. The same count holds for L≤exp((ln n)^(1+o(1))). If ln(2L)≤(ln n)^(a+o(1)) for fixed a>1, the bound is n^(1−1/a+o(1)).
* Without a condition on q, the same bounds hold unless the selected residues belong to O_C((ln(2n))^15) sets of the form y^e=z with 1≤e≤U. In this exceptional case the number of selected positions is at most

      O_C((ln(2n))^15) [1+L max_{1≤e≤U} gcd(q,e)/q].                     (1)

  For distinct selected residues one can also bound each such set's contribution separately by gcd(q,e). Thus a prime step order q>U suffices for the same bounds on distinct residues even if q≤LU.

A list starting at an arbitrary integer exponent is included by absorbing its starting power into c. In particular low collision entropy E_n(y)≤b ln 2 implies binary rank ≤b, since conditioning on the remaining sites of a dissociated mask bounds every atom by 2^(−rank). The required order cutoff concerns the selected mark y. The extra inequality q>LU, when used, concerns the step g.

## One affine line of native units

Use the [marked catalogue and rank-one progression lifting, (1)–(3)](slow-generators-in-short-multiplicative-progressions-at-any-order.md). Uniformly on this dyad its J=X^o(1) candidate labels, including all conjugates, are nontorsion units with degrees ≤D and log Mahler measures bounded by H₀≪_C h. Their least degrees after powering are ≥D₀. Fix one reduction place above p and select a label α_i over each selected residue. The cited sieve simultaneously lifts every relation ∏α_j^v_j=1 modulo the place on at most three labels for which Σv_j=0 and |v_j|≤V_X, to a characteristic-zero equality. This statement holds before selecting c, g or the indices. In brief, for each nonzero difference from 1 its integer norm has log absolute value at most D³(ln 2+3V_X H₀); there are O((1+J)^3(1+V_X)^2) choices. Taking V_X of order X^(1/3)/[(1+J)(1+D)(1+H₀)ln X] suffices.

Use additive notation [α] in the rational vector space of nonzero algebraic numbers modulo all roots of unity. If there are at least two selected indices i₀<i₁, the three coefficients i₁−i, i−i₀, i₀−i₁ have sum zero and give the multiplicative relation among c g^(i₀), c g^(i₁), c g^i. Hence there are fixed vectors A,V such that

    [α_i]=A+iV                                                         (2)

for every selected index. This remains true for repeated residues. With fewer than two indices all bounds are immediate.
  
For any label α, its stable field K_α=ℚ(α^m) can be obtained using a multiple m of all orders of root-of-unity ratios between its conjugates. Every multiple of m gives the same field. Put d_α=[K_α:ℚ], e_α=[ℚ(α):K_α]≤U and η_α=Norm_(ℚ(α)/K_α)(α). Then [η_α]=e_α[α], every positive power of η_α generates K_α, and ln M(η_α)=ln M(α). Indeed the relative conjugates differ by roots of unity of order dividing m, so η_α^m=α^(m e_α). Degrees and absolute Weil heights give the last equality.

We use two precise consequences of the [stable-unit packing and phase estimates, (4)–(5)](../../solved-conjectures/research/lehmer-mahler-measure/bounded-multiplicative-rank-gives-a-linear-count-at-one-exact-order.md). In a group of rank ≤2 modulo torsion, the η_α give O_C((ln(2n))^37) distinct classes modulo torsion over all stable degrees ≤D. This is (5) with exponent 36 per dyadic degree band. For each single class [η_α], the **actual values** α^(e_α) take at most O_C((ln(2n))^12) possibilities, by the cyclotomic phase bound following (5). Neither input needs an equal residue order; the exact-order restriction in that paper enters its final counting step. Here H₀ is bounded uniformly.

## Counting on the affine line

When A,V are linearly independent, the affine line (2) meets each rational line through zero at most once. Equal stable norm classes [η_i] would put both [α_i] on the same line through zero. Consequently the stable-unit packing bound already gives O_C((ln(2n))^37) selected indices, throughout L≤V_X.

In the remaining cases all classes [α_i] belong to one rational line through zero. All stable fields then agree with a single K. Indeed any two nonzero classes are rationally proportional; kill their torsion quotient in a power identity and take a further common multiple making both powers generate their stable fields. The intersection of this rational line with the free unit lattice of K has a primitive generator [γ]. For e_i=e_(α_i), write

    [η_i]=s_i[γ],     [α_i]=(s_i/e_i)[γ],      0<|s_i|≤T=C₂ ln³(2n).       (3)

For the height bound let d_K=[K:ℚ]. Dobrowolski for γ and deg γ≤d_K≤D≤n gives d_K h_abs(γ)≥ln M(γ)≫1/ln³(2n), including bounded degrees. Since η_i generates K, |s_i| d_K h_abs(γ)=ln M(η_i)≤H₀. This proves (3). The constants can be enlarged for small n.

If V≠0, the distinct rational numbers s_i/e_i depend affinely on i. The two chosen anchors give a common positive denominator

    M=e_(i₀)e_(i₁)(i₁−i₀) ≤ U²L.

Every reduced denominator divides M and is at most U. The reduced numerator is nonzero and its absolute value is at most T. Writing τ_≤U(M)=#{d:d|M, 1≤d≤U}, there are therefore at most

    2T τ_≤U(M)                                                          (4)

selected positions. For polynomial L, the usual divisor bound gives the stated result. The argument below handles the longer windows as well.

If V=0, the ratio s_i/e_i is a single nonzero rational. Hence each s_i determines e_i, with at most 2T possibilities. At each such e all [η_i] coincide and the phase estimate above bounds the number of actual values α_i^e by O_C((ln(2n))^12). Reduction confines the selected residues to the cosets in the statement. Once a coset and e are fixed, either there are no solutions or (c g^i)^e=z specifies one index class modulo q/gcd(q,e). Among the original L indices this gives at most 1+L gcd(q,e)/q solutions and at most gcd(q,e) distinct residues. This proves (1). In particular q>LU gives O_C((ln(2n))^15) indices in this case.

## Divisors in the longer windows

For any fixed 0<σ<1 and M≥1,

    ln τ_≤U(M) ≤ σ ln U + O_σ((ln(2M))^(1−σ)).                           (5)

Weight each divisor ≤U by (U/d)^σ and bound the resulting sum by the Euler product U^σ ∏_(p|M)(1−p^(−σ))^(−1). Its logarithm after subtracting σ ln U is O_σ(Σ_(p|M)p^(−σ)). For y=max(2,ln(2M)), the primes ≤y contribute at most Σ_(j≤y)j^(−σ)≪_σ y^(1−σ). The number of prime factors >y is at most ln M/ln y, giving the same bound for their contribution.

Here U≤n. If ln(2L)≤(ln n)^(a+o(1)) with a≥1 fixed, then ln(2M)≤(ln n)^(a+o(1)). For every fixed σ>1−1/a the error in (5) is o(ln n). Take a limit superior, then let σ decrease to 1−1/a. This proves τ_≤U(M)≤n^(1−1/a+o(1)), including the n^o(1) conclusion at a=1. This estimate concerns one original translated list; it does not give a count on the whole multiplicative group. In the torsion case a repeated residue enters the position count with its actual number of occurrences.

For longer windows take any fixed 0<θ<1 and suppose ln(2L)≤exp((ln n)^θ). In the two nonconstant cases the count is at most

    n exp[−(1−θ−o(1))(ln n)^(1−θ) ln ln n].                              (6)

The same bound therefore holds unconditionally on the good primes if q>LU, or for distinct residues if q is prime and q>U. To prove (6) for (4), put x=ln n, Y=2 exp(x^θ), v=ln Y and u=x/v. Then ln(2M)≤Y for large n. In the divisor Euler product take σ=1−(ln u)/v, which tends to one and lies in [1/2,1). For primes p≤Y, partial summation with the elementary bound π(t)≪t/ln t gives

    Σ_{p≤Y} p^(−σ) ≪ Y^(1−σ)/ln Y + ∫_{ln 2}^v exp((1−σ)s) ds/s
                    ≪ u + ln v.

Indeed the exponent is ≤1 up to s=1/(1−σ); after that point substitute t=(1−σ)s and bound the integrand by exp(t), whose integral is at most u. The primes above Y dividing M contribute at most (Y/ln Y)Y^(−σ)=u/v. Since σ≥1/2, the constant bounding the log Euler factors by their prime sums is absolute. This yields ln τ_≤U(M)≤x−u ln u+O(u+ln v). The factor 2T from (4) costs O(ln x), and u ln u=(1−θ+o(1))x^(1−θ)ln x, proving (6).
