# Counting slow multipliers over all orders below a power of the prime

Fix C>0 and 0<η<1. Put n=⌈C ln p⌉ and Sₙ(x)={∑ eⱼxʲ : eⱼ∈{0,1}, 0≤j<n}. For a fixed δ=δ(C,η)>0, on a set of primes of natural density one,

    #{x∈Fₚ× : (log₂ p)² ≤ ord(x) ≤ p^(1−η), |Sₙ(x)| ≤ p^δ}
        ≤ (ln p)(ln ln p)^(ln 2 + o(1)).                               (1)

This counts all the indicated orders together. It also holds in the norm-one group of order p+1 with cutoff (log₂(p²))², under either the ordinary binary test or the binary test on xʲ+x⁻ʲ for j=1,…,n. The input is the [count in any single subgroup of size at most a fixed power of p](../../solved-conjectures/research/lehmer-mahler-measure/exceptional-binary-generators-in-a-subgroup-of-prescribed-size.md).

Suppose a conjugacy-stable family of nontorsion algebraic units is given. Let λ be the Haar probability that the units fixed by a random absolute Galois automorphism have logarithmic Mahler measures arbitrarily close to zero. For each δ,η>0 with η<1 and each fixed positive integer J, the lower natural density of primes admitting at least J distinct residues x with

    ord(x)>p^(1−η),                 |Sₙ(x)| ≤ p^δ                       (2)

is at least λ. The residues can be chosen with multiplicatively independent algebraic lifts. This applies with λ=1 if there exists a sequence of Salem numbers tending to one with primitive Galois action on their inverse pairs, by the [fixed point criterion for this family](which-smaller-fields-control-the-prime-incidence-of-small-units.md). The value of λ for an arbitrary hypothetical failure of Lehmer remains undetermined.

## Covering orders simultaneously

Work on X<p≤2X and put m=p−1 or m=p+1. Proportions use the primes in the dyad as denominator. We use the dyadic Brun–Titchmarsh bound Pr(d divides m)≪1/φ(d) for d≤√X. [Montgomery–Vaughan inequality in these sieve lectures](https://www.math.utoledo.edu/~codenth/Spring_13/3200/NT-books/Lectures_on_Sieve_Methods-Richert.pdf#page=118)

For each fixed a>0, apart from o(X/ln X) primes, ln(m/rad(m))≤a ln X, where rad(m) is the product of its distinct prime factors. Indeed the largest square u² dividing m satisfies u²≥m/rad(m). The number of candidate integers with u≥X^(a/2) is O(X^(1−a/2)+√X) by summing X/u²+1 up to √(2X+1).

Take K→∞ with K=o(ln ln ln X) and y=X^(1/K). The dyadic mean of ∑_{ℓ|m, ℓ≤y} ln ℓ is O(ln y) by Brun–Titchmarsh and the prime sum ∑_{ℓ≤y} ln ℓ/(ℓ−1)≪ln(2y). Thus outside density zero this sum is at most (η/8)ln X. The repeated factors contribute at most (η/8)ln X there as well, after discarding o(X/ln X) more primes. Any q|m with q≤p^(1−η) has index I=m/q with ln I≥η ln X−o(1). The product d of distinct prime factors of I greater than y exceeds p^(2η/3) for all large X. The group of order q lies in the subgroup of order m/d≤p^(1−η/2). At most K+O(1) distinct primes greater than y divide m. All eligible orders therefore lie in a union of at most 2^(K+O(1)) such subgroups. Multiply the archived bound applied with η/2 by this covering number to obtain (1). For every ε>0 a fixed number of subgroups depending on η and ε also suffices outside upper prime density ε, by taking K large and fixed.

## How often can independent units all have small orders?

Take a list of nontorsion units of size ≤X^(Γ+o(1)), degree at most X^o(1), and absolute logarithmic height at most X^o(1). Fix a common reduction place above each prime. For fixed R≥4 assume Γ<1/(4R²). Let Lₚ consist of labels reducing into Fₚ× at individual orders at most p^(1−η). For ηR sufficiently large, their rank modulo roots of unity satisfies

    limsup Pr(rank Lₚ ≥ R)
       ≤ min(1, A [A ln(2R)/(ηR)]^⌊ηR/64⌋).                            (3)

Here A is absolute. The same right side applies to every such list. The starting dyad may depend on the list and on R. Fixed finite lists have Γ=0. Relations are measured among the algebraic labels.

For each 2≤k≤R put tₖ=1−3/(2(k+1)). The number of primes admitting k independent labels reducing into any single subgroup of order ≤p^tₖ is at most

    X^[kΓ+(1+1/k)tₖ+o(1)] = X^[1−1/(2k)+kΓ+o(1)].

Indeed the (V+1)^k products with exponents between 0 and V=⌈(2X)^(tₖ/k)⌉ yield two equal reductions. A nontrivial ratio minus one is a nonzero algebraic integer with logarithmic absolute norm O(V X^o(1)) in the compositum, as k is fixed. Sum over Oₖ(V^k) difference vectors and all tuples of labels. The total across these k is o(X/ln X). [Subgroup sieve](../../solved-conjectures/research/lehmer-mahler-measure/exceptional-binary-generators-in-a-subgroup-of-prescribed-size.md#a-sieve-for-independent-algebraic-generators) · [Pappalardi on orders of reduced groups](https://doi.org/10.1006/jnth.1996.0044)

Choose R independent labels from Lₚ, put Iᵢ=m/ord(xᵢ), with m=p−1, and for each prime ℓ|m write

    aℓ = ln ℓ/ln X,    wℓ = min(aℓ, 2/R),    mℓ = #{i : ℓ divides Iᵢ}.

For aℓ>2/R put k=⌈2/aℓ⌉, between 2 and R for large X. If mℓ≥k, those k independent labels belong on reduction to the subgroup of order m/ℓ≤p^tₖ. Indeed 3/(2(k+1))≤3aℓ/4 and ln p/ln X→1 uniformly. Outside the discarded primes this is impossible. Thus mℓ aℓ/R≤2/R for these ℓ, and mℓ aℓ/R≤aℓ always. Sum the logarithms of the R indices, losing at most R ln(m/rad(m)) from repetitions. This gives

    W(m) := ∑_{ℓ|m} wℓ ≥ η/2                                            (4)

except on a further o(X/ln X) primes. These R orders can be entirely different. The dyadic mean of W is O(ln(2R)/R) in the limit, by Brun–Titchmarsh for ℓ≤√X with the split at X^(2/R), and the pointwise bound of two larger prime divisors.

For (3), set k₀=⌊ηR/64⌋≥1. At a prime satisfying (4), sample k₀ distinct prime divisors without replacement with probabilities proportional to their remaining weights. Before each draw remaining mass is at least η/2−2k₀/R≥η/3. The conditional expected cost aℓ is at most

    (2/R)(∑_{ℓ|m}aℓ)/(η/3) ≤ 7/(ηR)

for large X. Markov gives probability at least 1/2 that the total cost is ≤1/2. Each ordered sample has probability at most (3/η)^k₀ times the product of its weights. Hence the sum of weight products over ordered distinct tuples of prime divisors with product ≤√X is at least (η/3)^k₀/2. Average this tuple sum over primes. Brun–Titchmarsh at the product modulus bounds it by an absolute constant times

    [∑_{ℓ≤√X} wℓ/(ℓ−1)]^k₀ ≤ [A₁ ln(2R)/R]^k₀

in the limsup, enlarging the absolute constant if necessary. Partial summation gives O(1/R) below X^(2/R) and Mertens' theorem gives O(ln(2R)/R) above. This proves (3). The same proof works for reductions into the norm-one group with m=p+1.

## Applying the rank estimate to small binary sums

Write H(β)=[Q(β):Q]h(β) for logarithmic Mahler measure of a unit. In the rational span, modulo roots of unity, of any fixed finite list of algebraic units, the nontorsion elements have H bounded below by a positive constant depending on the list. Indeed choose a number field K containing the list. Some positive power of each representative β is in K, on clearing rational denominators and torsion. If e=[K(β):K] and ν=N_{K(β)/K}(β), then ν^m=β^(me) for a suitable m with β^m∈K. Consequently h(ν)=e h(β)≤H(β). The element ν lies in K and is nontorsion, so Northcott gives the claimed lower bound.

On the event defining λ the subfamily fixed by g with H<δ/(2C) therefore has infinite rank. For each fixed R,J the event that g fixes R+J independent units in that subfamily contains the event defining λ. It is a countable union of events involving finitely many units. Approximate from inside to Haar probability ≥λ−ε by a finite list, then close the list under conjugacy. The condition of fixing some independent tuple in this finite list is conjugacy invariant. Chebotarev gives the same natural and dyadic prime density away from its finitely many ramified primes. At a common place the Frobenius-fixed units reduce into Fₚ.

For any fixed unit β, |Sₙ(β)|≤exp(nH(β)+O_β(ln(2n))). Place the sums in the integer lattice under all embeddings of Q(β), in intervals and disks of radii at most n max(1,|σβ|)ⁿ. Counting disjoint translates of a bounded fundamental domain gives the polynomial factor, counting complex coordinates twice. Reduction can only decrease support. Thus every selected root passes the p^δ test for large p. Distinct labels in the finite list have distinct reductions outside the finitely many prime divisors of norms of their nonzero differences. If fewer than J selected residues have order above p^(1−η), the small-order labels have rank at least R. Apply (3). The lower dyadic and natural densities in (2) are at least λ−ε minus the right side of (3). First let R→∞ with η fixed and then ε→0. This uses only Chebotarev in fixed finite extensions.

At λ=1 a diagonal choice yields a density-one set on which the number of such residues tends to infinity, their orders exceed p^(1−o(1)), and their binary support sizes are p^o(1). Use δ=η=1/j and J=j and let j increase sufficiently slowly on successive dyads. A lower bound on binary support uniform in the multiplier is still missing.

## A range of orders approaching the full group

Let N=⌈C ln X⌉ and h=B/N→0, with integer B≥1. At each prime let bₙ(x) be the maximum number of its first n sites on which every binary subset sum is distinct. Use the [moving algebraic catalogue and its rank estimate](how-many-slow-generators-can-share-an-order-or-a-multiplicative-pattern.md). There are constants K₀,C₁,c₁,C₂, depending at most on C, such that, with

    D=C₁B/√ln(1/h),      D₀=exp[c₁ h^(−1/3) ln(1/h)],

on all but o(X/ln X) primes the total count over orders satisfies

    #{x∈Fₚ× : K₀B<ord(x)≤p^(1−C₂h^(1/12)), bₙ(x)≤B}
       ≪ (D/√D₀) τ_{≤D/D₀}(p−1).                                      (5)

Here τ_{≤U}(m) counts divisors of m at most U. For D<D₀ the catalogue is empty. In particular any bound |Sₙ(x)|≤2ᴮ implies the rank test in (5). The divisor factor is at most (ln ln p)^(ln 2+o(1)) on a density-one set by the [truncated divisor estimate](../../solved-conjectures/research/lehmer-mahler-measure/exceptional-binary-generators-in-a-subgroup-of-prescribed-size.md#counting-generators-and-summing-over-orders).

Set T=⌊κh^(−1/12)⌋, with small fixed κ>0. Outside o(X/ln X) primes every subgroup of size at most p^(1−4/T) has labels of rank at most T. Inside such a subgroup and stable-degree band u≤d<2u, with u≥D₀, the cited packing bound gives at most

    exp[O_C(T⁴(ln(2T)+ln ln(3u)))] ≤ u^(1/4)

distinct seeds, including the possible torsion choices. The inequality holds on shrinking κ: at u=D₀ the logarithm of the left side is O_C(κ⁴ h^(−1/3) ln(1/h)), and its ratio to ln u decreases thereafter. At a seed z, every counted x satisfies xᵉ=z for some e≤D/u. Across the entire cyclic group the number of such x is at most

    ∑_{e≤D/u} gcd(e,m)
       = ∑_{v|m, v≤D/u} φ(v)⌊D/(uv)⌋ ≤ (D/u) τ_{≤D/u}(m),

where m=p−1. Summing over dyadic u beginning at D₀ gives O(D D₀^(−3/4) τ_{≤D/D₀}(m)) per subgroup.

To cover all the orders in (5), take y=X^(1/T²). The expected logarithmic contribution of distinct primes ℓ|m, ℓ≤y, is O(ln X/T²). Markov bounds the probability of exceeding (ln X)/T by O(1/T). The repeated contribution also exceeds (ln X)/T only on o(X/ln X) primes, by the square-divisor calculation above with a=1/T. This is uniform since T=O((ln X)^(1/12)). For index m/q≥p^(10/T) up to the harmless factor 1−1/p, the product d of its large distinct primes then exceeds p^(7/T). Its complementary subgroup has order m/d≤p^(1−4/T). At most T²+O(1) large primes divide m. Thus the number of subgroups in this cover is at most 2^(T²+O(1))≤D₀^(1/4) for all large X. Taking C₂ large enough gives (5).
