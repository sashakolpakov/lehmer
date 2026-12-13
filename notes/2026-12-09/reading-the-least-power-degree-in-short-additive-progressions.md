# Reading the least power degree in short additive progressions

Let p be prime, q = ln p, and x a retained multiplier in the [two-lag model](the-large-eigenvalues-at-one-order-from-two-consecutive-dilations.md). Thus x has order greater than √p and its first ⌊√q⌋ powers have at most exp(⌊√q⌋/2) distinct binary sums. Use its marked nontorsion algebraic unit α, of degree d ≤ √q and logarithmic Mahler measure H < ln 2. Put

    L = ⌊q^(1/12)⌋,      J = ⌊q^(2/3)⌋,      K = ⌊exp(q^(1/3))⌋.

For a nonnegative integer r, search the strides 1 ≤ j ≤ J. At one stride require all L elements 1,xʲ,…,x^((L−1)j) to lie in a progression

    a₀ + {k₁a₁ + ⋯ + kᵣaᵣ : k_l ∈ ℤ, |k_l| ≤ K},

with coefficients a_l chosen freely in the prime field. Call this the additive test. The projective test allows one common invertible fractional linear transformation before placing the elements in the progression. All transformed elements must be finite. The progression may have repetitions.

Let d_* be the least degree of ℚ(αᵐ) over positive integers m. Let v_* be the number of distinct rational lines of the conjugates of α in the multiplicative group of algebraic numbers modulo roots of unity tensored with ℚ. At every sufficiently large p, simultaneously for every retained mark and all integers 0 ≤ r ≤ (ln q)/20,

* the additive test succeeds exactly when d_* ≤ r;
* the projective test succeeds exactly when v_* ≤ r.

One has v_* = d_* or d_*/2. The latter occurs precisely when the conjugates of a suitable least-degree power are paired by inversion. In particular the growing degrees obtained by taking irreducible radicals of one fixed source all have the same two eventual ranks. Thus the two searches return the actual ranks whenever those ranks lie within the growing tested range.

For example, the degree-ten Lehmer Salem number and all of its irreducible radicals give additive rank ten and projective rank five at retained reductions. Any two distinct conjugates of a Salem number have nontorsion ratio: an automorphism taking one of them to the unique expanding root would otherwise take the other to a second root of the same expanding modulus. Taking a radical leaves the least power degree and the multiplicative lines unchanged. For the degree-ten source the trace field has defining polynomial T⁵+T⁴−5T³−5T²+4T+3. It has five traces, one for each inverse pair.

## How many consecutive powers can have small rational affine dimension?

Work over the algebraic numbers. Distinct conjugates have equal positive absolute logarithmic height. Hence two conjugates give the same rational multiplicative line precisely when they agree up to a root of unity after possibly inverting one. Kill the finitely many torsion ratios and torsion products by a common power. The field degree of that power is the number of distinct conjugates modulo torsion (without inversion), namely d_*. After this operation either there are no inverse pairs, or by Galois transitivity every conjugate has its distinct inverse present. This proves the assertion about v_*.

For any positive stride and any run of r+2 consecutive indices, the powers have rational affine dimension >r whenever d_*>r. Otherwise they admit a representation by r rational coordinates and a translation. Extend the embeddings of the source field to the field of all coefficients. The sequence of constants 1 and the r+1 conjugate exponential sequences chosen from different torsion classes would lie in the span of the same r+1 rational coordinate columns, including the constant column. Their evaluation matrix contains a nonsingular Vandermonde matrix, a contradiction. Coefficients of an affine-span representation can be taken algebraic since all values here are algebraic.

For the projective version take any algebraic invertible fractional linear transformation G, any positive stride j, and r+1 conjugates α_l on distinct rational lines. Extend the corresponding embeddings to the coefficients of G and denote their images by G_l. If the finite values G(α^(ji)) lie in an affine rational space of dimension ≤r on a run, then 1 and the r+1 sequences G_l((α_l^j)^i) satisfy a nonzero linear relation with algebraic constant coefficients there. Clearing the denominators gives an exponential sum on i with at most 2^(r+1) different bases: each is the product over a subset of the α_l^j. A Vandermonde matrix shows that vanishing at 2^(r+1) consecutive indices gives vanishing at every integer index, after identical bases have been combined.

Here is why this last identity is impossible. Raise the α_l^j to a common positive power killing the torsion of the group they generate. On indices divisible by that power the finitely generated group is free. Represent its elements by Laurent monomials in a basis. Distinct monomials evaluated on all integer powers are independent sequences, again by Vandermonde. The cleared identity would therefore be a Laurent polynomial identity. In the resulting rational function field, the nonconstant functions G_l(X^(v_l)) live on pairwise nonproportional character vectors v_l. They and 1 are linearly independent. Indeed when the transformations are affine or have their pole at zero the nonconstant terms are distinct Laurent monomials. Otherwise each function has a pole along a divisor X^(v_l') = c with v_l' a primitive vector parallel to v_l and c nonzero. This is an irreducible divisor by a change of integer basis. No other function has that pole, and invertibility of G_l prevents cancellation with its numerator. The cases for the pole are shared by the conjugate transformations. This proves the native obstruction on any such run.

## An integer test for a moving projectivity and moving progression

Fix r and set M = (r+2)2^(r+1)+r+1. Consider the first M consecutive indices of the chosen stride. These residues are distinct for sufficiently large p since MJ < √p. Suppose they pass the modular test. Let U be the integer matrix with rows (1,k₁,…,kᵣ) supplied by the progression. The symbols k_l may be chosen separately at each site, with absolute values at most K. Over the rationals remove every row whose removal lowers the rank of U. There are at most r+1 such rows, and the remaining rows have no such row: the removed coordinates occur with zero coefficient in every row relation and form independent summands of the row matroid. The remaining positions still contain a run of at least 2^(r+1) consecutive indices. Write m for their number and U' for the remaining matrix. It still has its constant column. For the additive case at r=0 two consecutive positions suffice; for all r≥0 the indicated run is also of length at least r+2.

Take an integral basis over ℚ for the left nullspace of U'. Its coefficients are bounded by C_r(2K)^(r+1), using minors of a maximal nonsingular square submatrix and forming one dependence for each other row. For each remaining position at least one of these relations has a nonzero coefficient there. Every basis row c has Σ_i c_i=0. Its reduction gives a relation on the columns in the prime field; only this direction is needed.

For an affine transform, every such relation annihilates the vector (x^(ji)). If all those relations annihilate the native vector (α^(ji)), then it is a linear combination over the algebraic numbers of the rational columns of U', furnishing the excluded native affine representation when d_*>r. Otherwise one signed integer-coefficient evaluation vanishes modulo p but is nonzero at α.

For the nonaffine case there is a finite pole z different from all the observed field elements. Subtract the constant and divide by the nonzero scalar in the partial fraction formula for the transformation. The resulting vector (1/(x^(ji)−z)) still belongs to the span of the columns of U' because 1 is a column. For every basis relation c put

    Q_c(T,Z) = Σ_i c_i ∏_(k≠i) (T^(jk)−Z),

where indices range over the remaining positions in [0,M). Its Z-degree is at most m−2 by the zero coefficient sum. Homogenize to degree m−2 in the pole coordinate. At T=x these forms have the common root z.

If v_*>r, the forms at T=α have no common projective zero. At a native pole coordinate Z=α^(ji) some relation has c_i≠0 and the remaining roots are distinct. A common finite zero away from those coordinates would put the whole native vector of reciprocals in the column span of U', contradicting the native projective bound on the surviving run. A common zero at infinity would give Σ_i c_i α^(ji)=0 for every c, by the coefficient of Z^(m−2); this is the excluded affine case since d_*≥v_*. For r=0 the tests already fail when there are two distinct inputs; below one may take r≥1.

Take one nonzero native form. Its finitely many projective roots can be avoided by a single integer linear combination of all the forms, with each coefficient between 0 and m inclusive: each root excludes a proper hyperplane of coefficients and there are at most m−2 roots. The homogeneous resultant of the selected pair is therefore an integer polynomial W(T) with W(α)≠0 and W(x)=0 modulo p. The coefficient choice is made at α, but both original forms still vanish at the modular pole. For fixed r, the product and Sylvester determinant bounds give

    deg W ≤ C_r j,       ln ‖W‖₁ ≤ C_r ln(2K).

Indeed there are boundedly many factors, each T-exponent in a factor is at most Mj, and all coefficient norms before taking the determinant are at most C_r(2K)^(r+1). The affine case above has the same bounds. For a nonzero native evaluation its absolute norm is bounded by exp(d ln‖W‖₁+(deg W)H). Reduction at the marked place makes that norm divisible by p. This is impossible since d ln(2K)+jH = O(q^(5/6)+q^(2/3))=o(q) uniformly. Thus a positive test forces the corresponding native rank bound. The same argument applies at other parameters whenever C_r(d ln(2K)+jH)<ln p and the observed residues are distinct.

## Realizing the minimum in the prime field

It remains essential to find a short enough stride even when α varies. Let E=ℚ(α) and let F be the field of a positive power of least degree. Write e=[E:F] and η=N_(E/F)(α). If ℚ(αᵐ)=F, then ηᵐ=α^(em); in particular αᵉ/η is a root of unity in E. Every positive power of η generates F, and its logarithmic Mahler measure equals H. When either tested rank is at most r we have D = [F:ℚ] ≤ 2r. By the [root-of-unity estimate for retained unit fields](when-two-square-root-sized-frequency-sets-detect-the-same-number-field.md#size-of-one-compatible-family-and-the-diagonal-obstruction) the number w of roots of unity in E is O((ln(3d))⁵). Indeed the relative-height bound there gives φ(w) ≪ (ln(2d))⁴ for a nontorsion unit of degree-normalized height <ln 2 in E, and w/φ(w) ≪ ln(3d). Here φ is Euler's totient.

No two distinct conjugates of η have torsion ratio, by power stability. Consequently any conjugate has at most one partner with which its product is torsion. If partners exist they form a pairing, and all these products are conjugate by transitivity. Their common order h satisfies φ(h)≤D² since one such product belongs to the compositum of two degree-D fields; hence h≤2D⁴. If there are no partners put h=1. Then

    j = ewh ≤ C √q (ln(3q))⁵ (2r)⁴ < J,        β = αʲ = η^(wh).

All powers of β still generate F, and the number of rational multiplicative directions remains v_*. Also H_β = ln M(β) = wh H. When the additive test is used, β lies in a field of degree d_*≤r. For the projective test without inverse pairs use the identity as well. In these cases reduce the first L powers of β in its usual integral power basis. The companion matrix has row and column sum norms at most D+2ᴰexp(H_β), so the integer coordinates at position i have logarithmic size O((i+1)(D+H_β+1)).

With inverse pairs the automorphism β↦β⁻¹ fixes ℚ(τ) of degree v=v_*=D/2, where τ=β+β⁻¹. Use the fractional linear map

    G(z) = (z−1) / ((β−β⁻¹)(z+1)).

It puts every G(βⁱ) in ℚ(τ). For an explicit bound write G(βⁱ)=S_i(τ)/(2+C_i(τ)), where S_i(τ)=(βⁱ−β⁻ⁱ)/(β−β⁻¹) and C_i(τ)=βⁱ+β⁻ⁱ. Both polynomial sequences satisfy the recurrence A_(i+1)=τA_i−A_(i−1); their integer polynomial coefficient norms are at most 2^(i+1). Pairing inverse conjugates gives ln M(τ) ≤ v ln 2+H_β. Multiplication by τ in its power basis is thus an integral matrix of norm at most exp(O(v+H_β+1)). The matrices for S_i(τ) and 2+C_i(τ) have entry sizes at most exp(O((i+1)(v+H_β+1))). The latter is invertible because β is nontorsion. Cramer's rule gives rational coordinates with a common denominator at each i and with logarithms of numerators and denominator at most O(v(i+1)(v+H_β+ln(2v))). Clearing the denominators across all i<L costs O(v L²(v+H_β+ln(2v))) in the logarithms. For r ≤ (ln q)/20 this is O(q^(1/6)(ln(3q))¹⁰) < q^(1/3) eventually, with absolute constants. Hence the common denominator survives reduction and the integer coordinates fit the allowed sides. The projectivity itself is invertible at xʲ, with no sampled pole, since ord(x)>√p and 2jL<√p. Reducing the power basis divided by the common denominator supplies the field progression generators. This proves the converses uniformly, including moving ranks.

For the forward implications at moving rank, use the explicit determinant sizes from the next section. Here M≤q^(1/20) eventually, so d ln‖W‖₁ = o(q) from d≤√q and ln(2K)=O(q^(1/3)). Also (deg W)H = O(M³J) = o(q). The needed length M is less than L. This completes the uniform all-prime identification.

In particular, if the projective rank is bounded by a fixed r, all the measured labels have H bounded below by the positive minimum for nontorsion units of degree at most 2r and measure below 2, via η. As r increases this lower bound is allowed to deteriorate. The finite tests separate growth of the degree caused by extracting radicals from growth of the least power degree of the source. A uniform Mahler gap in the latter case remains open.

## A lower bound on the original binary sums with a growing rank cutoff

Take n=⌈log₂p⌉. For the projective test with L,J,K as above the following bound holds even without the short binary prefix assumption. On a single density-one set of primes, simultaneously for all x of order >√p, all integers 1≤r≤(ln q)/20 at which the test succeeds, and all subsets I⊂[0,n) of sites,

    ln |{Σ_(i∈I) ε_i xⁱ : ε_i∈{0,1}}|
        ≥ c |I| [ln ln(6r)/ln(6r)]³.                                      (1)

The same inequality holds for minus the log fair collision probability. In particular every fixed rank gives a positive rate on every mask while allowing the direction generators, the fractional linear map and the stride to depend on the prime.

For retained multipliers (1) in fact holds at every sufficiently large prime. Use the first n₀=⌊n/2⌋ sites. If a signed difference at α there is nonzero, its absolute norm is at most n₀ᵈ exp((n₀−1)H) < p, because d≤√q and H<ln 2. Thus every modular fiber on this prefix is exactly its native fiber. The native maximum-atom bound at width n₀ gives negative log maximum atom ≥ c n₀ H uniformly for 0<H<ln 2. This follows from the increasing lower bound I(H) with I(H)/H tending to one at zero, cited in the original-word lifting proof below. Adding the remaining independent digits cannot increase a maximum atom. The all-prime rank identification gives d_*≤2r at a positive test; its relative norm has measure H, so Dobrowolski and the translated-mask estimate below give (1).

Let E denote minus the log maximum atom of the full fair word. It suffices to consider E ≤ h₀n for a sufficiently small absolute constant h₀. The [original-word lifting theorem](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom) provides a marked unit α with H ≤ CE/n, degree O(n), and native negative log maximum atom ≤2E at width n. This unit is nontorsion at the orders considered: a root of unity of degree O(n) has order O(n²), also bounding its order on reduction. At the native word length k=⌊2h₀n/ln 2⌋+1 the digits cannot all yield distinct sums, since otherwise conditioning on the later sites would bound the full maximum atom by 2⁻ᵏ. Thus α satisfies a nonzero signed polynomial of width k. Taking all irreducible factors and their conjugates gives exp(O(h₀n)+O(ln n)) candidate labels. Choose h₀ so small that across each dyad X<p≤2X there are at most X^(1/4) choices for large X. The two possible values of n are harmless.

Write Q=ln X. Uniformly in the allowed ranks, M=(r+2)2^(r+1)+r+1 ≤ Q^(1/20) eventually, and M ≤ L. It suffices to enumerate the integer coordinate matrices on the first M sites and the strides, since the field-valued directions and the projectivity have already been eliminated. There are at most

    exp(O(rM Q^(1/3))) (2Q)² = exp(o(Q))

templates, including rank choices and the harmless dyadic variation of K and J (use their maxima). Use only the labels with v_*>r for each template. For each such pair the native argument selects a single nonzero witness for finite poles and an affine witness, independently of the prime. Each has degree O(M³j) and log coefficient norm at most

    O(M² + Mr ln(2K) + Mr ln(2r) + M ln(2M)).

Indeed the kernel basis uses (r+1)-row minors, the pole forms multiply at most M binomials, and the final determinant has at most 2M rows. This estimate includes the short integer combination used in the determinant. Each nonzero native witness has absolute norm with logarithm bounded by a fixed polynomial in Q. It can account for only polynomially many primes in the dyad. The union costs at most X^(1/4+o(1)) prime characteristics. For all other sufficiently large primes, success of the finite test forces v_*≤r for the lift of every slow original word. This implication needs no uniform converse for growing r.

The relative norm η above therefore has degree d_*≤2r, is nontorsion, and has logarithmic measure H. Dobrowolski's bound, with bounded degrees absorbed by Northcott's theorem, gives H ≥ c[ln ln(6r)/ln(6r)]³. Combining with H≤CE/n proves the full-word minimum-entropy estimate. The case E>h₀n follows by decreasing the absolute constant. The [translated-mask entropy inequality](fair-collision-growth-on-every-mask-in-the-multiplicative-order-band.md) gives collision entropy on I at least |I|E/(4n). Support log size is at least collision entropy. This proves (1). [Dobrowolski's theorem](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/34/4/102213/on-a-question-of-lehmer-and-the-number-of-irreducible-factors-of-a-polynomial)

For example, passing at r of order ln ln p gives a per-site bound of order [ln ln ln ln p / ln ln ln p]³. The rank in the denominator is a measured geometric property of these short orbit samples. Formula (1) does not force every high-order multiplier to pass at a uniformly bounded rank.

## A limit on the converse

There is also an unconditional example at unbounded measured rank. For every fixed rank cutoff R, on a positive lower proportion of primes in every sufficiently large dyad there is an x of order above √p whose original binary support at n=⌈log₂p⌉ is at most p^(0.38), but which fails even the projective test at rank R.

Indeed for primes l≥7 the polynomial T^(2l)−T^(l+1)−T^l−T^(l−1)+1 is irreducible, reciprocal, and has a unique strictly largest-modulus conjugate. Its logarithmic Mahler measure tends to a constant at most π/12 < 0.38 ln 2. Choose l>R sufficiently large and fix one root α. It is power-stable by the unique-largest-modulus argument, so its two ranks are 2l and l. On the primes split completely in its normal closure its reductions have order above √p outside a density-zero set by the fixed-source order bound. For a fixed unit the native binary support at any width k has log size at most kH+O_α(ln(2k)), by counting in the embedding box; reduction can only decrease it. Applied at k=n this proves the claimed exponent, and applied at k=⌊√q⌋ this gives retention since H<1/2. The signed prefix factor selected at each sufficiently large such prime is the native minimal polynomial: a signed prefix return with nonzero value there would have absolute norm ≤ (2√q)^(2l) exp(√q H)<p. The rank identification now proves failure at R. The lower prime proportion can depend on R. The example has a positive limiting logarithmic Mahler measure. [Irreducibility and the limiting measure](../../solved-conjectures/research/lehmer-mahler-measure/small-reciprocal-measures-with-unbounded-pure-crossing-denominator.md) · [Largest-modulus property](../../solved-conjectures/research/lehmer-mahler-measure/long-power-trace-deficits-with-normalized-discriminant-above-one.md) · [Prime order estimate](which-primes-can-detect-powers-and-radicals-of-one-small-unit.md#orders-at-all-residue-degrees)
