# Testing binary growth when the shifted prime has boundedly many factors

Fix 0<η<1, n=⌈log₂p⌉, and let Sₙ(x) be the set of binary sums of the first n powers of x in Fₚ. For integer B≥2 consider primes with a factorization

    p−1 = u ℓ₁ ⋯ ℓₛ,     u≤B,     s≤B,     ℓⱼ distinct primes >p^(1/B).     (1)

At such a prime count only exact orders q>p^(1−η) divisible by u and dividing p−1. The index of q is a squarefree product of large primes. For all sufficiently large p the factorization in (1) is unique up to permutation. There are at most 2ᴮ candidate orders. Write Nₚ(q,δ) for the number of x of order q with |Sₙ(x)|≤p^δ.

Lehmer's conjecture is equivalent to the following statement. There exists δ>0 such that, **for every fixed B≥2 and c>0**, the number of primes X<p≤2X satisfying (1) with Nₚ(q,δ)≥c ln p at some tested q is o(X/(ln X)²).

More precisely, if Lehmer fails, then for every fixed δ>0 and 0<η<1 there are finite B and positive c,c′ such that **at least c′X/(ln X)² primes in every sufficiently large dyad** have (1) and at least c ln p slow generators at one of the tested orders. The quantitative exceptional-prime scale matters since the primes used in the proof have relative density zero. The integer B can depend on the low-measure sources. The criterion at one prescribed B, or with index exactly one, remains open.

Under Lehmer, Theorem 4(c) of the published finite-field formulation, taken with exponent 1/2, bounds the number of bad primes up to 2X by O(√X) at some fixed δ>0. All chosen orders exceed the required cutoff, and the prefix through degree ⌊log₂p⌋ is the n-site word for every odd prime. [Finite-field theorem](https://arxiv.org/pdf/1810.13363#page=3)

## A sieve on primes dividing p−1

On X<p≤2X let P be the primes for which p−1 has no prime divisor in (y,z], where z=X^θ. Here y will be a sufficiently large fixed constant and θ a sufficiently small fixed positive constant. Write

    V(y,z) = ∏_{y<ℓ≤z} (1−1/(ℓ−1)) ≍ ln y / ln z.

For a fixed finite Galois extension L/Q take y larger than every prime dividing its discriminant. For any nonnegative class function of Frobenius F on Gal(L/Q) with Haar mean F̄>0, and θ sufficiently small in terms of L, one has

    (1/2) F̄ Π_X V(y,z) ≤ ∑_{p∈P}F(Frobₚ) ≤ 2 F̄ Π_X V(y,z),               (2)

for all sufficiently large X. Here Π_X=Li(2X)−Li(X). For F=1 the same absolute bounds hold for all sufficiently small absolute θ. The Chebotarev version of Bombieri–Vinogradov gives a level D=X^τ with τ(L)>0 for progressions modulo integers prime to the discriminant. In the class-weighted dyadic count, the main density at d dividing a product of band primes is F̄/φ(d). The sum over d≤D of absolute errors is O_{L,F,A}(X/(ln X)^A) for any fixed A, on decreasing τ if necessary. Partial summation gives the unweighted prime counts. The dimension-one upper and lower sieve weights at level D have absolute value ≤1 and Euler product V(y,z). For τ/θ sufficiently large their main terms lie between 3/4 and 5/4 of this product, by the fundamental lemma. The error is o(Π_X V). The dimension constant is absolute since the local density is at most 1/(ℓ−1), with ℓ>y≥3. [Chebotarev distribution in progressions](https://arxiv.org/pdf/1405.5486#page=3) · [Fundamental lemma and sieve weights](https://arxiv.org/pdf/1602.03140#page=31)

The complementary estimate is uniform in the progression modulus. For every d≤√X and sufficiently small absolute θ,

    Pr_{p∈P}(d divides p−1) ≪ 1/φ(d).                                      (3)

Use (2) for F=1 in the denominator. If d contains a band prime the numerator vanishes. Otherwise write p=dk+1. The interval for k has length X/d. For primes ℓ≤w=X^ε₀ remove the class dk+1≡0 when ℓ∤d, with a small fixed absolute ε₀ and θ≤ε₀. In the band remove k≡0 too. These two classes are distinct. Apply the upper sieve of dimension two at level X^(1/4) to this interval, taking ε₀ sufficiently small. For each squarefree sieve modulus h the count of forbidden classes is at most 2^ω(h), and the summed remainder is O(X^(1/4)ln X). The upper main term is at most an absolute constant times

    (X/d) ∏_{ℓ≤w, ℓ∤d}(1−1/ℓ) ∏_{y<ℓ≤z}(1−1/(ℓ−1))
       ≪ X V(y,z)/(φ(d) ln X).

The first product omits primes dividing d and the second records the extra class in the band. The sieve dimension bound is uniform in d since omitting classes only decreases the local densities. The remainder is smaller than this upper bound even at d=√X. This proves (3) with an absolute constant independent of L,y,θ.

## The low-order rank on the selected primes

For a fixed finite list of algebraic units put Rₚ equal to the characteristic-zero multiplicative rank modulo torsion of the listed units reducing into Fₚ× at orders at most p^(1−η). As before, use one place over p. The same constant below applies to every fixed list and every allowed fixed y,θ:

    limsup E_{p∈P} Rₚ ≤ Mη.                                                 (4)

An exceptional set of ordinary prime density zero could remove the whole sample here. Fix a threshold r≥4. The [clipped-divisor rank proof](counting-slow-multipliers-over-all-orders-below-a-power-of-the-prime.md#how-often-can-independent-units-all-have-small-orders) discards O(X^(1−cᵣ)) primes for independent tuples in small subgroups, by its norm bound with catalogue exponent zero. Its repeated-prime calculation excludes O(X^(1−cη)+√X) integers where the repeated part of p−1 has log larger than (η/4)ln X. Both errors are negligible relative to |P|≫X/(ln X)². Outside these errors rank at least r entails

    ∑_{ℓ|p−1} min(ln ℓ/ln X, 2/r) ≥ η/2.

At each such prime sample k=⌊ηr/64⌋ prime divisors without replacement with probabilities proportional to the remaining clipped weights. For ηr large the remaining mass exceeds η/3. The expected sum of their logarithms divided by ln X is at most 7k/(ηr). With probability ≥1/2 their product d is at most √X. The sum of weight products over these ordered tuples is therefore at least (η/3)^k/2. Averaging on P uses only the upper bound (3) for these d. The resulting limsup tail probability is at most min(1,C[C ln(2r)/(ηr)]^k), with an absolute C. Summing weights over a single prime with denominator φ(ℓ) costs O(ln(2r)/r) by Mertens' estimates. Summing the tails yields (4). First take the limsup termwise up to the finite list size, then bound by the convergent infinite sum. Thus Mη is independent of the field level τ and the choice of θ.

## Producing slow generators with few prime factors in the index

Assume Lehmer fails. Fix δ,η and an integer k>12Mη+8. Use the [finite selection from the alternating-block theorem](testing-lehmer-only-at-orders-above-any-fixed-power-of-the-prime.md#a-direct-proof-with-a-finite-list-also-at-completely-split-primes) to choose k distinct irreducible nontorsion unit polynomials with logarithmic Mahler measures below δ ln(2)/4. Across their combined conjugates every subset of labels has cardinality at most three times its multiplicative rank. Take L to be the compositum of their splitting fields. Only now choose y,θ for (2). Thus the large list may reduce the available sieve level without affecting the required number k.

For the function F counting the total number of degree-one roots in the list, Burnside gives F̄=k. Outside finitely many primes the number of low-order roots is at most 3Rₚ. Equations (2) and (4) put the liminf mean number of high-order roots over P at ≥k/4−3Mη>1. Since F is bounded by the fixed sum of degrees, some fixed proportion σ>0 of P in each sufficiently large dyad has a listed reduction z₀ of order q₀>p^(1−η). This works for any fixed number of independent high-order roots by increasing k before choosing L.

The part u of p−1 on primes ≤y can be bounded by a fixed integer at a cost below σ/4. For each prime ℓ≤y apply (3) at a fixed high power ℓⁱ and sum the resulting 1/φ(ℓⁱ) over this finite set. Choose i large before X tends to infinity. Every remaining u divides a fixed integer U₀. The primes for which some ℓ>z has ℓ²|p−1 are at most O(X/z+√X) by counting integers divisible by such squares, hence negligible relative to P. Thus all prime factors beyond u are distinct and >X^θ, with at most 2/θ of them, and an integer B large enough in terms of U₀,θ gives (1).

Let U be the factor of (p−1)/q₀ supported on primes ≤y. Put Q=q₀U. The group of order Q has an element z₁ with z₁^U=z₀ and order Q, because reduction of units modulo Q onto units modulo q₀ is surjective. The order Q contains the entire small part u. At each such prime z₁ is a root of one of the finitely many fixed polynomials Pᵢ(T^U) with U|U₀. Each irreducible factor has log Mahler measure at most that of Pᵢ, because M(Pᵢ(T^U))=M(Pᵢ) and all factors are monic integral. The archimedean box bound supplies a fixed m₀ such that ln |Sₘ(z₁)|≤(δ ln 2/2)m for m≥m₀, simultaneously for all these reductions.

For every b≤n/(4m₀) coprime to U₀, b is also coprime to p−1 for large X, since all remaining primes dividing p−1 exceed X^θ. There are ≫n such b by periodicity. Taking the unique b-th root of z₁ in its cyclic subgroup gives distinct order-Q elements. Splitting the n positions into b residue classes bounds their log support by (δ ln 2/2)(n+b)<δ ln p. This gives the asserted count and completes the equivalence.

In particular one may require every prime factor of the index to exceed any prescribed Y(p)=p^o(1), Y(p)→∞, with allowance o(X/(ln X)²) exceptional primes per dyad. In the preceding witnesses all primes dividing the final index exceed Y(p) eventually.

## A positive proportion at any fixed logarithmic power

For any prescribed A>0 the cutoff (ln p)^A for prime factors of the squarefree index can be attained on a positive proportion of all dyadic primes. Use y=(ln(2X))^a and z=(ln(2X))^A with 0<a<A. The main product tends to a/A. Bounds (2)–(4) have the same constants and hence give a proportion σ of P with a high-order root, independent of a for the fixed list. By (3) the mean log of the distinct small-prime factors ≤y is O(a ln ln X). The repeated log part is bounded in probability under P. Indeed the same bound (3) applied at prime squares up to √X and fixed high powers shows the repeated part is bounded outside an arbitrarily small fixed proportion, and squares with prime >X^(1/4) affect only O(X^(3/4)+√X) integers. Choose a small enough, after σ is known, that the full small part is ≤√ln X outside a loss of less than σ/2. Repeated primes beyond z are absent on a further loss tending to zero by the same square bound and (3). The [exact fiber count](clearing-small-index-primes-without-losing-the-number-of-binary-generators.md) then supplies ≫n multipliers at the saturated order. For its coprimality and φ(p−1)/(p−1) factors, (3) bounds the expected sum of 1/ℓ over ℓ|p−1, ℓ>L by O(1/L) up to √X, with O(1/√X) above. The periodic small-prime sieve applies under this same probability measure.

## What happens on lifting the residual index to full order

Take 0<η<1/2 and any fixed ε>0. In the construction one can discard o(X/(ln X)²) further primes so that whenever Q has index I>1, every primitive generator w with wᴵ=y above any of the constructed slow generators y has

    −ln Pr(W(w)=W′(w)) ≥ (1−2η−ε)ln p.

Here W,W′ are independent fair n-site binary words. Thus these primitive lifts have at least p^(1−2η−ε) binary subset sums. For η=0.01 the lower exponent can be any fixed number below 0.98. This concerns lifts of the exhibited family.

The finite list supplying z₁ gives wᵛ=z₁ with v=Ib, p^(1/B)<v≤(2X)^η O(ln X). For any fixed nontorsion unit α in the list there is tα such that every complex root of Pα(T^v) has degree ≥v/tα. Indeed in K=Q(α) the relative norm of a v-th root has positive height e h(α)/v, where e is its relative degree. Northcott gives a positive lower bound on this norm's height in K. The same holds for conjugates. Here v/tα>n for all large X. For each nonzero signed difference word D(T) its resultant with Pα(T^v) is a nonzero integer of logarithmic absolute value at most

    v deg(Pα) ln(2n) + n ln M(Pα),

by evaluating at the roots. A prime where the word returns at any of the candidate w divides this resultant. Sum its dyadic prime-divisor count over the O(X^η ln X) possible v and the finite list, starting at v>ntα. The bound for any one nonzero word is X^(2η+o(1)). At each p let Tₚ be the largest fair collision probability over the candidate w, taking zero for an empty set. The identical-word event has probability 2⁻ⁿ≤1/p. For other words the sum over p of (Tₚ−2⁻ⁿ)₊ is at most X^(2η+o(1)), because the maximum of individual probabilities is at most the probability of the union at that prime. There are O(1) possible n per dyad, so each word distribution can be averaged separately. The number of primes with Tₚ>p^(−1+2η+ε) is O(X^(1−ε/2)) for 0<ε<1−2η. The other ε are immediate. This loss is negligible on the scale in (1). [Fractional-power resultant and binary entropy](when-fractional-powers-can-both-have-small-binary-entropy.md)

## For Salem numbers the small factor is exactly two

If there are Salem numbers tending to one, the same lower bound c′X/(ln X)² holds with u=2 in (1) for every fixed δ,η as above. Thus (p−1)/2 is squarefree and all its prime divisors exceed p^(1/B). This implication needs no classification of the Galois groups of Salem numbers.

A Salem polynomial with r inverse pairs has r multiplicatively independent representatives modulo torsion: after sending any one to the real pair by an embedding, all the others have modulus one. In a relation that embedding forces the selected exponent to vanish. For the i-th source let E be the compositum of the previous splitting fields. Choose rᵢ≥3[E:Q] and the log Mahler measure below δ ln(2)/4, possible under the hypothesis by Northcott. In the splitting group of that source the normal subgroup H fixing the intersection with E has index at most [E:Q], hence every H-orbit of pairs has at least three members. Indeed all H-orbits have equal size by transitivity, and there are at most [E:Q] of them. For any subset of roots keep one representative per touched pair, then omit one more from each fully represented H-orbit. At least a third of the original roots remain. These representatives are jointly independent across the selected sources. In a relation consider its last source. Its part is fixed, modulo torsion, by every element of H since these elements lift while fixing the preceding fields. The H-action is by signed permutations on the independent representatives of the inverse pairs. An invariant vector has support a union of full H-orbits. Every orbit has an omitted coordinate, so the vector is zero. Descend through the sources.

Take L as the compositum of the chosen splitting fields and fix y≥3 greater than all its ramified primes. Set m=4 times the product of the odd primes up to y. In addition to the band sieve require p≡−1 modulo m. This forces the part of p−1 supported at primes ≤y to equal two. The Haar mean number of fixed roots per source, conditional on inversion on the m-th roots of unity, is at least one. In fact the Frobenius coset in Gal(L(μₘ)/Q) is cH′, where c is complex conjugation and H′ fixes Q(μₘ). The mean number of fixed roots over the coset counts H′-orbits preserved by c, by averaging the permutation representation over H′ and taking its trace after c. The orbit containing a real Salem root is preserved. All discriminant primes of L(μₘ) are ≤y. Apply (2) in this extension at a sufficiently small θ to the numerator counting roots and to the denominator with just the imposed congruence.

The rank cost in this conditional count is still bounded by an absolute function of η. For d≤√X coprime to m the Chinese remainder theorem puts p≡1 modulo d and p≡−1 modulo m in a single reduced progression modulo md. The argument of (3) now has interval length X/(md) and first local product at most O(md/[φ(md)ln X]). Its numerator is ≪X V/[φ(m)φ(d)ln X], with an absolute limsup constant. The modulus m is fixed while X tends to infinity. The denominator has a matching factor 1/φ(m) by (2). Remove the sole factor 2 at cost ln(2)/ln X from the clipped sum before sampling. All remaining divisor tuples are coprime to m. There is slack to do this since the repeated log part was bounded by (η/4)ln X and the summed log indices are at least (η−o(1))ln X. One can therefore choose the size of the Salem list using a bound independent of m before fixing y,m,θ. The fixed-root first moment supplies high-order slow roots on a positive fraction of these sifted primes. Remove large square divisors as before. If the seed order is odd, negating the seed doubles its order and preserves its logarithmic Mahler measure on the algebraic list. For even order keep the seed. Binary interlacing over odd b≤n/(4m₀) supplies c ln p generators of one even order, as claimed.
