# When projectively compressed powers force binary growth at the original multiplier

Let n=⌈log₂p⌉, and let E(x) be minus the natural logarithm of the largest atom of the sum of independent fair bits on 1,x,…,xⁿ⁻¹ in the prime field, for x≠0. Write h=E(x)/n and q=ln p. Take h₀>0 sufficiently small and, when 0<h≤h₀, put

    L=ln(1/h),        B(n,h)=n h²/(L ln L).

A projective transformation below can be chosen after seeing p, x and all the sites. It acts on the projective line, and the tested image coordinates are finite.

There is an absolute integer b₀≥6 with the following properties. In any interval of U+1 exponents consider the distinct powers of x which one projectivity sends into an arithmetic progression of length K. Allow any progression of nonzero common difference. Consider these three tests:

* More than b₀ distinct powers have such images.
* Four powers at exponents i,i+j,i+2j,i+3j have such images, with ordₚ(xʲ)>6. In this test use U=j.
* For some j≥1 with ordₚ(xʲ)>6 one has xʲ+x⁻ʲ=a/b modulo p, with coprime nonzero integers a,b and p∤ab.

At every prime and for the original h≤h₀ there is a single marked unit α with degree d≪hn, log Mahler measure H≪h, and d≪hn/(L ln L) if α is nontorsion. The respective tests force

    q ≤ d ln(8K²)+2U H,       q ≤ d ln(8K²)+2jH,
    q ≤ d ln(2|b|+|a|)+2jH.                                              (1)

In particular if any test has bounded coordinate parameters and stride or window O(n), the original fair binary growth rate is bounded below at every sufficiently large prime, with constants depending on these bounds. The conclusion holds for any multiplicative order in the first test.

For every fixed A>1, outside O_A(X/(ln X)^A) primes in each dyad X<p≤2X, the respective implications sharpen to

    ln[p/(K³ U⁴)]     ≤ C B(n,h)+O_A(ln(2n)),
    ln[p/(K³ j²)]     ≤ C B(n,h)+O_A(ln(2n)),
    ln[p/(|ab| j²)]   ≤ C B(n,h)+O_A(ln(2n)).                            (2)

All integer parameters, progressions, projectivities, starting exponents and multipliers are simultaneous on these primes. In particular, if the respective denominator in (2) is at most p^(1−ε), then

    −ln Pr(two independent fair sums on J agree)
        ≥ c |J| √[ε ln(2/ε) ln ln(eᵉ/ε)]                                 (3)

for every J⊂{0,…,n−1}, on the same good primes for all fixed 0<ε≤1. The bound is uniform for moving ε≥C_A ln(2n)/n as well. Its conclusion is about the original multiplier x. The tests may occur well outside the measured binary word. The previous [three-jump theorem](../../solved-conjectures/research/lehmer-mahler-measure/three-power-jumps-in-one-short-arithmetic-progression.md) permits affine coordinate changes. The [projective intersection theorem](../../solved-conjectures/research/lehmer-mahler-measure/how-projective-images-separate-a-short-geometric-progression.md) compares a geometric progression to a projective image of another geometric progression.

## When powers have rational projective coordinates

Let α≠0 be algebraic. Suppose an invertible projectivity G over the algebraic closure takes more than b₀ distinct αⁱ, i∈I, into the rational projective line. Set i₀∈I and g=gcd{|i−i₀|:i∈I}. Then β=αᵍ satisfies β+β⁻¹∈ℚ. Conversely, if this trace is rational, the entire coset αⁱ⁰β^ℤ has rational coordinates under a single projectivity.

To prove the first assertion, fix any automorphism σ of the algebraic closure. The projectivity (σG)⁻¹G contains the pairs (αⁱ,(σα)ⁱ) on its graph at the selected sites. These pairs lie in a group of rank at most one. A graph y=(a x+b)/(c x+d), ad−bc≠0, different from y=kx and y=k/x, contains only an absolute number of points in any rank-one or rank-zero multiplicative group. Indeed cxy+dy−ax−b=0 has three or four nonzero terms. On dividing by one of its monomials, the finite-rank unit equation theorem bounds the solutions with no proper vanishing subsum by an absolute number. The tuples of monomial ratios determine x,y, since any three vertices of the unit square give a basis of its difference lattice. For four nonzero terms a proper vanishing subsum partitions them into two pairs. Cancellations pairing along parallel sides would give ad=bc. The diagonal pairing fixes xy and y/x, giving at most two points. Take b₀ larger than these absolute bounds. [Evertse, Schlickewei and Schmidt, Theorem 1.1](https://arxiv.org/pdf/math/0409604#page=2)

Therefore (σG)⁻¹G is a dilation or an inverted dilation. Ratios to the i₀-th value give σ(α^(i−i₀))=α^(±(i−i₀)) for all selected i, with one sign for this σ. Bézout gives σβ=β or β⁻¹, as required. For the converse, if β is rational use scaling. Otherwise β is quadratic and the nontrivial conjugation sends β to β⁻¹. After scaling away αⁱ⁰, the projectivity z↦(z−1)/[(β−β⁻¹)(z+1)] takes every β-power to a rational point, including infinity if it occurs.

For four equispaced exponents, write z=αʲ. The cross ratio in the ordering (1,z,z²,z³) is

    [(z²−1)(z³−z)]/[(z³−1)(z²−z)]
           = (z²+2z+1)/(z²+z+1)
           = (z+z⁻¹+2)/(z+z⁻¹+1).                                       (4)

Four distinct powers ensure the denominators are nonzero. A rational cross ratio therefore forces z+z⁻¹∈ℚ without a unit-equation estimate.

For any nontorsion algebraic unit α, a power β with rational trace forces H(α)≥ln φ, where φ=(1+√5)/2. Indeed η=N_{ℚ(α)/ℚ(β)}α is a unit of degree ≤2, is nontorsion by ηᵍ=β^[ℚ(α):ℚ(β)], and H(η)≤H(α) by the product of conjugates and the positive-part inequality. A nontorsion unit of degree ≤2 has log measure at least ln φ from its integral trace and norm ±1. For torsion α, rational trace of β gives ord(β)∈{1,2,3,4,6}. In the first test this would give at most six distinct selected values; in the other two tests their marked power has order greater than six.

## Preserving the original word and the projective coordinates

Use the [all-prime marked lift for the observed atom](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom). It gives an irreducible unit polynomial P marked at x, d≤C E(x), H≤Ch and native width-n negative log maximum atom at most 2E(x), also in the torsion case. Native negative log collision probability is at most twice native negative log maximum atom. The [common-precision estimate (1)](common-precision-layers-of-congruent-power-relations.md) applied to every nontorsion such α gives d≪hn/(L ln L): first ln(n/d)≥L−O(1), then use its lower bound for collision entropy. Take h₀ small enough that H<ln φ.

Absorb the progression's affine parametrization into the projectivity. Subtract the smallest selected exponent so that the exponents belong to [0,U], by precomposing a dilation. Three distinct x-powers and their distinct integer images in [0,K) determine a unique projectivity; the corresponding native powers are distinct because they reduce to distinct field values. An additional pair with source T^i and integer image r is compatible precisely when the two four-point cross ratios agree. Clearing denominators gives an integral test F of degree ≤2U and coefficient one-norm ≤8K²: each side contains two differences of monomials and two differences of integer coordinates. All the physical comparisons vanish modulo p. If they vanished at α, the unique native projectivity through the three base pairs would have all the given rational values, contradicting the preceding section. Thus some comparison is nonzero at α. In the equispaced case the same assertion follows already from (4). Alternatively, if the grid cross ratio is A/B with |A|,|B|≤K², equation (4) gives the degree-2j test B(T²ʲ+2Tʲ+1)−A(T²ʲ+Tʲ+1) of one-norm ≤7K². All ratios use nonzero denominators at the actual four distinct residues; the two possible quadratic tests need only be used when their values at α are nonzero, as just proved. For a rational trace use b(T²ʲ+1)−aTʲ directly. At any actual relation the marked prime divides the nonzero integral norm; its log size is at most d ln‖F‖₁+(deg F)H. This proves (1).

## Counting the tests on one set of primes

Work in X<p≤2X, Q=ln X. There are at most two possible n. Bin h downward by factors of two up to h₀, using h≥ln 2/n. For a bin with upper end h′, B(n,h′)≪B(n,h). The nontorsion candidates over the entire dyad have degrees ≤D≪nh′/[ln(1/h′) ln ln(1/h′)] and log measures ≤Ch′. At degree d, Dubickas–Konyagin bound the logarithm of their count by O(dh′+√d); at every occupied nontorsion degree Dobrowolski gives √d≪dh′. Summing degrees costs O(ln(2n)). The torsion candidates are among the Φ_s with φ(s)≤Cn, hence s≤2(Cn)², and have the same polynomial counting overhead. Thus the combined list contains at most exp(C B(n,h)+O(ln(2n))) polynomials. These bounds permit h′ to vary with n. [Polynomial count with its uniform degree and measure hypotheses](dissociated-original-sites-from-several-prime-directions.md#counting-small-rank-multipliers-at-a-prime-and-across-a-dyad)

For the first test, enumerate only nonzero norms. Translating the four exponents together only scales the cross-ratio numerator and denominator by a common monomial; four ordered sites in a window have O((1+U)³) normalized exponent patterns. Translating all four grid coordinates together does not affect their differences, leaving O(K³) patterns. In the second test there is only one stride to choose, and O(K³) ordered integer-coordinate patterns. In the third test there are O(V ln(2V)) pairs 1≤|ab|≤V, including signs. The norm of each nonvanishing test accounts for at most [d ln(2+‖F‖₁)+(deg F)H]/Q dyadic primes. In the parameter range relevant to (2) the heights, degree and strides are ≤O(X); this last bound costs O(n^C U), where U is replaced by a stride cap for the last two tests. Consequently the dyadic prime counts in height and stride bins with upper ends K,U (or V,U) are at most

    exp[C B(n,h)+O(ln(2n))] · K³ U⁴,  K³ U²,  V U²,

respectively, with the exponential prefactor applying to each expression. There are O(n^C) bins including those for h. Discard the bins in which the corresponding count, including this overhead, is at most X/(ln X)^(A+C₁) with C₁ sufficiently large to pay for all bins. Every violation of (2) falls into a discarded bin, by increasing the constants and absorbing dyadic rounding. This proves (2) on a single set of primes for all the indicated parameters.

The function h↦h²/[ln(1/h) ln ln(1/h)] is increasing for small h. At h a sufficiently small absolute multiple of √[ε ln(2/ε) ln ln(eᵉ/ε)] it is smaller than a fixed small multiple of ε. Equations (2) thus force E(x)≥c n√[ε ln(2/ε) ln ln(eᵉ/ε)] when the logarithmic margin dominates O_A(ln(2n)), with the already-fast h>h₀ included by decreasing c. Finally the [translate-cover inequality (1)](fair-collision-growth-on-every-mask-in-the-multiplicative-order-band.md) at L=n gives collision entropy on every mask J at least |J|E(x)/(4n), proving (3).

## A family specified by the trace of the original field multiplier

For each fixed 0<ε<1/2, at every good prime p all x with integer trace representative 3≤[x+x⁻¹]≤p^(1−ε) satisfy (3), after omitting the bounded number of residues with ordₚ(x)≤6. There are p^(1−ε)+O(√p ln p) such multipliers before this finite omission. Indeed the nonzero Fourier coefficients of the trace-value counting measure are the complete Kloosterman sums Σ_{x≠0} e_p(t x+t/x), of absolute value at most 2√p by Weil. Completion of the interval indicator costs O(ln p) in normalized Fourier one-norm and the zero coefficient gives the stated main term. Of these multipliers at most p^(1−ε−η+o(1)) have order at most p^(1−ε−η), for fixed 0<η<1−ε, by summing φ(s) over divisors s of p−1 up to that cutoff. Thus the actual high-order family has the same leading cardinality. For the every-prime bounded trace example xʲ+x⁻ʲ=3 with ordₚ(xʲ)>6 and j=O(n), (4) gives cross ratio 5/4, realized by the four integer coordinates 0,3,6,8. The bounds throughout permit slow multipliers with no tested incidence. [Weil’s complete Kloosterman bound](https://doi.org/10.1073/pnas.34.5.204)

## Counting the trace criterion at one prescribed order

For any interval I of residues and any s dividing p−1, the number of x of exact order s with x+x⁻¹ in I is

    φ(s)|I|/p + O(2^ω(s) √p ln(2p)),                                       (5)

where ω counts distinct prime divisors. Indeed for a subgroup of index k and t≠0, its exponential sum at t(x+x⁻¹) is the complete sum for t(yᵏ+y⁻ᵏ) divided by k. This rational function has just two poles, each of order k, and p does not divide k. The rational-function Weil bound is at most 2k√p, hence at most 2√p after division. Equivalently, average the complete multiplicatively twisted Kloosterman bound over characters trivial on the subgroup. Möbius inversion over the divisors of s now gives the nonzero-frequency bound 2·2^ω(s)√p for exact order s. The zero frequency is φ(s). Fourier completion against the interval yields (5). [Weil bounds for ordinary and multiplicatively twisted Kloosterman sums](https://www.sciencedirect.com/science/article/pii/S0022314X02000112)

In particular, fix 0<ε<1/2 and η>0. For every s ≥ p^(1/2+ε+η) dividing p−1, the trace interval [3,⌊p^(1−ε)⌋] contains the traces of (1+o(1))φ(s)p^(−ε) such generators, uniformly in s. This uses φ(s)≥s p^(−o(1)) and 2^ω(s)=p^o(1). At p in the common set for (3), each of these generators satisfies the exponential bound on every subset of the original sites. In particular the criterion identifies (1+o(1))φ(p−1)p^(−ε) primitive roots. This count still permits some other generators at that very order to have small binary support.
