# When binary sums at growing radicals cover every residue

Fix a Salem number α < √2, with degree d, logarithmic measure H = ln α, and u = d−2 conjugates on the unit circle. Take γ with γᵇ = α and [ℚ(γ):ℚ(α)] = b; the minimal polynomial of γ is then P_α(Tᵇ). In ℤ[γ] take any ideal of finite index P ≥ 2 and put q = ln P. Let τ be the least n for which the ordinary binary sums on 1,γ,…,γⁿ⁻¹ represent every residue class. In particular one may take any root of P_α(Tᵇ) in a prime field, and P equal to that prime. As q tends to infinity, uniformly for 1 ≤ b ≤ √q,

    q − ub ln(q/b) − O_α(b)  ≤  Hτ
        ≤  q − ub ln(q/b) + (db/2) ln b + O_α(b).                 (1)

All choices of ideal and reducing root are allowed. The constants can depend on the fixed source α. For b comparable to √q and d>4, the upper bound lies below q by at least (d/2−2−o(1)) b ln b. For Lehmer's degree-ten Salem number this coefficient is 3. The known [fixed-radical covering estimate](../../solved-conjectures/research/lehmer-mahler-measure/binary-coverage-for-units-with-a-small-salem-power.md) gives a bounded error for each fixed γ, with a constant dependent on γ and its power. Formula (1) controls that dependence in a family of growing degrees. Roots of arbitrarily small hypothetical Salem numbers would change the source on which the constants depend.

## Binary sums in a product of real boxes

Write O = ℤ[α]. The ordinary power basis gives ℤ[γ] = ⊕_(a=0)^(b−1) γᵃ O. Use one copy of the real embedding space of O in each lane, taking real and imaginary parts at the complex places. The lattice in these coordinates has determinant Δ_αᵇ for a fixed Δ_α>0. The ideal lattice has determinant P Δ_αᵇ.

By the [native binary interior theorem, equation (5)](../../solved-conjectures/research/lehmer-mahler-measure/a-single-binary-window-covers-every-small-salem-reduction-at-the-volume-threshold.md#completing-an-arbitrary-residue-class), for all sufficiently large k the sums on α⁻ᵏ,…,αᵏ contain every O-point in a translate of a coordinate box. Its two real radii are at least c_α αᵏ and all u other real radii are at least c_α k. Decrease c_α once to inscribe a rectangular box in the complex-coordinate ball. The product over b lanes then contains only binary-representable lattice points, using disjoint sites a+bi with −k ≤ i ≤ k. Multiplying every representative by the unit αᵏ permutes the quotient and turns these sites into [0,b(2k+1)). It suffices that every ideal class meet this translated product.

Let K denote the centered product of boxes of exactly these radii and N=db. Scale coordinates by their radii to turn K into the unit cube. The scaled ideal lattice has determinant

    P (Δ_α c_α^(−d))ᵇ / (α^(2kb) k^(ub)).

By Minkowski's convex body theorem it contains a nonzero vector v of sup norm at most C_α [P/(α^(2kb)k^(ub))]^(1/N), denoted by L. In the original coordinates form the N ideal vectors γⁱv, 0 ≤ i < N. They are independent because v is nonzero in the field and γ has degree N. Multiplication by γⁱ permutes the b lanes and multiplies each lane by αʲ for an integer 0 ≤ j ≤ d. These multiplications expand scaled sup norms by at most a constant depending only on α. At a complex place both coordinates have the same radius. Each coordinate of each scaled vector is therefore bounded by C_α L.

## Rounding the lattice coordinates

Expand the target in the N independent ideal vectors and take the integer parts of the coefficients. What remains is f ∈ [0,1]ᴺ. Write A for the scaled matrix of these vectors divided by C_α L; all entries have modulus at most one. Spencer's discrepancy theorem gives a signing with row sums O(√N) for every subset of its columns, padding the other columns by zero. This also rounds f to a binary vector w with ‖A(f−w)‖∞ ≤ C√N. For dyadic f of precision 2⁻ʲ, apply the signing to the columns with odd numerator, then round those numerators up or down one. The error at this step is at most C2⁻ʲ√N. Sum over the precisions; for general f take dyadic approximants and use the finiteness of the possible binary vectors. [Spencer, *Six standard deviations suffice*](https://doi.org/10.1090/S0002-9947-1985-0784009-0)

Thus the ideal lattice comes within scaled sup distance s = C'_α L√N of every point. If s ≤ 1, every translate of K meets every ideal class. This applies to the specific translate supplied by the binary interior theorem, so the quotient is covered at width b(2k+1).

Choose the least sufficiently large k with

    2kbH + ub ln k ≥ q + (db/2) ln b + C''_α b.

With C''_α large this makes s ≤ 1. For 1 ≤ b ≤ √q one has k comparable to q/b with constants depending only on α, uniformly for large q: testing fixed positive multiples of q/b brackets the crossing, as b ln q = o(q). One increment in k changes the left side by O_α(b). Consequently ln k = ln(q/b)+O_α(1), which gives the upper half of (1).

For the lower half, the number of ordinary native sums on l sites at α is at most C_α exp(lH)(1+l)^u. At each place, sum the bounds on the individual powers, then count order points in the resulting box by enclosing translates of a fixed fundamental cell. Taking products over the b lanes bounds the support at width n by exp(nH)[C_α(1+⌈n/b⌉)^u]^b. Reduction cannot increase this count. Apply the bound at τ, where the modular support is P, and use τ = O_α(q) from the upper bound. This proves (1).

## An exact transfer at the original logarithmic word length

There is also a bound in the other direction on the first additional collision after reduction. Write x for the residue of γ. The native and modular binary partitions are identical throughout the range

    nH + ub ln(1+n/b) + (db/2) ln b + C_α b < q.                            (2)

Indeed a difference of two words decomposes as a = Σ_(r<b) γʳ a_r with signed digits on each α-lane. For each embedding σ of ℚ(α), choose λ with λᵇ=σα. The b extensions evaluate a by the discrete Fourier transform of the vector (λʳ σa_r) at the bth roots of unity. By the arithmetic-geometric mean inequality and Parseval the product of their absolute values is at most

    (Σ_(r<b) |λʳ σa_r|²)^(b/2).

Here |λʳ| ≤ max(1,|σα|). At the expanding place, geometric summation gives |σa_r| ≤ C_α α^(n/b). At the contracting place it gives a constant bound, and at each neutral place the bound is 1+n/b. Multiply over σ. The absolute norm is at most exp(nH) (1+n/b)^(ub) (C_α√b)^(db). Every nonzero element of the ideal has absolute norm at least P because its principal ideal is contained in the given ideal. This proves (2), including preservation of every word multiplicity and every mask of sites.

In particular take P=p prime and n=⌈log₂p⌉. Since H<ln 2 and b≤√ln p, (2) holds for all large p uniformly in the roots and in b. The product of the native lane supports then gives

    ln |S_n(x)| = nH + ub ln(n/b) + O_α(b).                                (3)

For a single α-lane of length l, the upper bound used above matches the lower bound c_α exp(lH) l^u for large l. The translated native box on [−k,k] contains ≫_α α^(2k) k^u order points, by comparison with translates of one fixed fundamental cell. Shifting the interval gives the lower bound at l=2k+1, and monotonicity gives it for the intermediate lengths. The b lanes of lengths ⌊n/b⌋ and ⌈n/b⌉ are linearly independent over the source field in their respective powers of γ. Multiplying the support counts proves (3). The same proof of (2)–(3) allows substantially larger degrees. For any fixed 0 < ε < 1−H/ln 2, it applies uniformly at every root with

    b ≤ (2/d)(1−H/ln 2−ε) q/ln q.                                         (4)

Indeed nH = (H/ln 2)q+O_α(1), (db/2)ln b ≤ (1−H/ln 2−ε)q for sufficiently large q, and the increasing function b ln(1+n/b) is O_(α,ε)(q ln ln q / ln q) throughout the range. The minimum lane length tends to infinity, as required by the native count. This enlargement concerns the actual support at length n; the covering-time assertion (1) above is stated for b ≤ √q.

For the application to actual prime fields, write b comparable to √q with fixed comparison constants. Then ln(q/b)=ln b+O(1). As u=d−2, the leading saving below q in the proved upper bound is (d/2−2)b ln b, up to O_α(b) with the comparison constants fixed. Such radicals at reducing primes are not merely formal. For any fixed α with H<1/2, a positive lower proportion of primes in each sufficiently large dyad support a common order above √p with ≫_α√ln p different inverse exponents 1 ≤ b ≤ a√ln p producing retained roots yᵇ=α mod p of irreducible P_α(Tᵇ). This is the [fixed-source coprimality and degree argument](when-two-square-root-sized-frequency-sets-detect-the-same-number-field.md#size-of-one-compatible-family-and-the-diagonal-obstruction), taking the primes split in α's normal closure and using its fixed-source order estimate. For retention, use a fixed exponent strictly between H and 1/2 in the native support bound at lane length ≥⌊1/a⌋. Removing the smallest c_α√ln p indices with a sufficiently small c_α leaves ≫_α√ln p comparable degrees. The argument applies in particular to the degree-ten example. It gives uniformity in the radical degree of that one source. A lower bound for H uniform in the underlying Salem number is still open.
