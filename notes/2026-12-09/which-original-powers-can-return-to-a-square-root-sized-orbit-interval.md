# Which original powers can return to a square-root-sized orbit interval?

Write q=ln p, m=⌊√q⌋ and t=⌈q/8⌉. Retain x∈𝔽ₚ of order greater than √p if its first m consecutive powers have at most exp(m/2) binary sums. Take the least r for which the set B of all h∈𝔽ₚ with ‖hxⁱ/p‖≤r for 0≤i<t has size at least √p. Write L_x(j)=ln|B∩x^(−j)B| for integers j≥0. Let α be a root of any marked monic irreducible factor of a signed return of width m, K=ℚ(α), d=[K:ℚ] and H=ln M(α). We have 0<H<ln 2 and d≤m. Choose a degree-one place 𝔭 with α↦x.

At **every** sufficiently large prime and every lag j,

    (q/2−jH)₊−C d ln(2d) ≤ L_x(j)
        ≤ min(ln|B|, |q/2−jH|+C d ln(2d)).                              (1)

Thus the prescribed lag nearest to q/(2H) has overlap at most exp(O(d ln(2d))). Even among integer multiples of the original t there is one within t/2 of q/(2H); its overlap is at most exp(tH/2+O(d ln(2d))). The upper bound in (1) applies to two separated windows also when j>t.

Fix A>1. Outside O_A(X/(ln X)^A) primes of each dyad X<p≤2X one has, simultaneously for every retained mark, its allowed factors and all j≥1,

    (q/2−jH)₊−C d ln(2d) ≤ L_x(j)
        ≤ max((q/2−jH)₊, ln(2j)) + C_A(d+1) ln(2q).                    (2)

For a list of at most L positive integers bounded by U, prescribed for the dyad before choosing p or x, the upper bound there improves to

    L_x(j) ≤ max((q/2−jH)₊, ½ ln(2UL)) + C_A(d+1) ln(2q).               (3)

The good set in (2) works for all exponents simultaneously. The extra deletion for (3) may depend on the preassigned lists. In particular all subpower original exponents beyond q/(2H) have overlap p^{o(1)} on the good set, even considerably after the first predicted time of small overlap. For a fixed source the upper bound past that time is O(j(ln p)^{C_A(d+1)}) on the cardinality. At a single prescribed exponent as large as p^κ with κ<1, (3) gives at most p^{κ/2+o(1)} points provided jH≥q/2. The qualifier on how the list is prescribed matters: the field identity x^(p−1)=1 is available at every prime.

## The height barrier at an individual prime

Use the [height formula for the measured interval](the-number-field-height-of-every-rich-dilation-of-a-measured-power-interval.md). If h_K(z)=d h(z) is the projective logarithmic height and M(y) is the least such height of an element of K reducing to y≠0, then

    ln |B∩y⁻¹B| = (q/2−M(y))₊+O(d ln(2d)).

A minimum exists. Distinct lifts z,z′ of a nonzero residue satisfy

    q ≤ h_K(z−z′) ≤ h_K(z)+h_K(z′)+d ln 2.                              (4)

The first inequality follows by summing the positive finite valuations of the nonzero difference, with residue degrees and the prime logarithms: the one place 𝔭 already contributes ln p. Their sum is at most h_K(1/(z−z′))=h_K(z−z′).

For y=xʲ the native lift αʲ has height jH. If it is a height minimizer, the formula gives (q/2−jH)₊ within its error. Otherwise use (4) to get M(y)≥q−jH−d ln 2. The lower bound holds in either case because M(y)≤jH. This proves (1).

There is a corresponding all-prime exclusion for *two* original directions, including ones far from the start. If M(xᵃ),M(xᵇ)≤w with a<b, then either (b−a)H≤2w or (b−a)H≥q−2w−d ln 2. In the range (b−a)H<q−2w−d ln 2 every intermediate M(xⁱ), a≤i≤b, is also at most w. Indeed the ratio of the two minimizers and α^(b−a) must coincide by (4), since the ratio has height at most 2w. If θ is the first minimizer, j↦h_K(θαʲ) is convex on the integers, by extending the archimedean terms ln⁺|σθ(σα)ʲ| as positive parts of affine real functions. The denominator ideal stays fixed because α is a unit. Convexity proves the intermediate assertion. Applying the measured-height formula on both sides translates these height cutoffs to overlap cutoffs with its explicit error.

## Excluding accidental small-height lifts along the actual orbit

Put Q=ln X. There are at most exp(Cd) possible marked minimal polynomials of each degree d: all are monic with nonzero constant and Mahler measure at most 2. The upper bound follows for instance from the degree-d counting theorem with T=2; bounded degrees can be included by increasing C. It suffices to fix one abstract root per polynomial, since we allow every prime and place of that number field. [Dubickas and Konyagin, Theorem (iii), pp. 327–328](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=3)

For each such K, the number of possible θ with h_K(θ)≤w, 0≤w≤Q, is at most exp(2w+C(d+1)ln(2Q)), with an absolute C. This is the denominator-ideal count and archimedean packing used in the [all-dilation height formula](the-number-field-height-of-every-rich-dilation-of-a-measured-power-interval.md#counting-the-rich-multipliers). If θ≠αʲ, the number of dyadic prime characteristics where they reduce to the same finite nonzero residue at some degree-one place is at most

    [h_K(θ)+jH+d ln 2]/Q.                                                (5)

Indeed the height of θ−αʲ bounds the sum of positive finite valuations over *all* prime ideals, counting their residue degrees. This argument allows the possible places to vary with the prime and the pair. There is no unramified-prime cost in (5).

Given a prescribed list of size ≤L with j≤U, assume 1≤L,U and UL≤2X, since otherwise (3) follows from |B|=√p+O(q). For each d≤√(Q+ln 2) set

    w_d = (Q−ln(2UL))/2 − C′_A(d+1)ln(2Q).

When w_d<0 the desired (3) is already trivial at this d after adjusting C_A. Otherwise sum (5) over the L exponents, all possible θ of height at most w_d, and the indicated marked polynomials. Because H<ln 2 and d≤√(Q+ln 2), each comparison costs at most C(U+1) characteristics. The total for degree d is at most

    CL(U+1) exp(2w_d + C(d+1)ln(2Q)).

The choice of C′_A makes its sum over d at most X/Q^{A+3}. At any remaining prime, whenever M(xʲ)≤w_d on the preassigned list, its minimizer equals αʲ. If instead M(xʲ)>w_d, the logarithmic overlap is at most (q/2−w_d)₊+O(d ln(2d)). Since q=Q+O(1), these alternatives prove (3). Finally apply this argument to the O(Q) dyadic exponent blocks up to √(2X), with U≤2j at every index j in the block and L≤U. Beyond √(2X) use |B|=√p+O(q). This proves (2) with the stated common exceptions.

For the original choice j=t and small H, the native term q/2−tH dominates these bounds. The longer orbit segment now has an explicit range devoid of other high-overlap directions, but its initial high-overlap interval still depends on H.

## An arbitrary starting multiplier

On the good set of (2), fix 0<δ<1/4, ε>0 with κ=1/2−2δ−ε>0, and U=⌊p^κ⌋. In every segment y,yx,…,yxᵁ, simultaneously for all y≠0, the indices of residues with M(yxⁱ)≤w=δq form an integer interval, possibly empty, with at most 1+2w/H indices. Thus two separate visits to this height sublevel on a multiplicative orbit have a gap exceeding U between consecutive components. A prescribed positive integer stride s satisfying sH>2w admits at most one such index on any progression of that stride and total exponent span ≤U.

To see this, take any two hits, at a<b. If their minimizers are θₐ and θ_b, then θ_b/θₐ has height at most 2w and reduces to x^(b−a). In the dyadic block of the exponent b−a≤U the sieve cutoff w_d in the proof of (2) exceeds 2w for all sufficiently large primes: its lower bound is q/2−ln(4U)−O_A((d+1)ln(2q)) and d≤√q. The ratio therefore equals α^(b−a). In particular (b−a)H≤2w and every intermediate point lies in the sublevel by convexity. The argument allows y outside the subgroup generated by x.

For actual measured overlaps, replace w by δq+C d ln(2d) and increase the constant in the conclusion by an absolute factor. All indices with |B∩(yxⁱ)⁻¹B|≥|B|p^(−δ) in such a segment lie in one interval of length at most 1+[2δq+O(d ln(2d))]/H. Between any two of them the overlap stays at least |B|p^(−δ) exp(−O(d ln(2d))). The margin εq in the sieve pays the two height errors. The exact interval statement concerns the height sublevel; the two comparisons specify the tolerance for the measured counts.
