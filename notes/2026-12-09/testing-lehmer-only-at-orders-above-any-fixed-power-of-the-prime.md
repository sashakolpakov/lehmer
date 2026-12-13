# Testing Lehmer only at orders above any fixed power of the prime

Fix 0<η<1, let n=⌈log₂p⌉, and let Sₙ(x) be the set of binary subset sums of 1,x,…,xⁿ⁻¹ modulo p. The following are equivalent, using the archived Galois block theorem for reduced reciprocal units.

1. Lehmer's conjecture holds.
2. There exists δ>0 such that on a set of primes of natural density one every x∈Fₚ× of order greater than p^(1−η) satisfies |Sₙ(x)|>p^δ.
3. There exists δ>0 such that on a set of primes of natural density one the largest number of x of any one exact order q>p^(1−η) with |Sₙ(x)|≤p^δ is o(ln p).

The constant η may be fixed as small as desired before choosing δ. If Lehmer fails, for every fixed η,δ>0 with η<1, a positive lower proportion of primes in every sufficiently large dyadic interval have at least c ln p such multipliers at a single order q>p^(1−η), with c=c(η,δ)>0. The argument does not reach q=p−1. It gives no positive support exponent for all the multipliers in 2.

The implication 1⇒2 follows from Theorem 4(c) of the published finite-field formulation. Its degree cutoff ⌊log₂p⌋ gives the listed width n for odd primes, and all the orders tested here exceed its lower cutoff for large p. The implication 2⇒3 is immediate. We prove the reverse implication below. [Finite-field formulation, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3)

## The rank of the roots fixed at one prime

If Lehmer fails, take a sequence of distinct reduced reciprocal nontorsion units, with minimal polynomials Pᵢ, degrees dᵢ tending to infinity and logarithmic Mahler measures Hᵢ tending to zero. Integrality and the nonreciprocal gap reduce the problem to reciprocal units. Descent by the product of each torsion-ratio conjugacy class preserves its measure. Northcott gives divergence of the resulting degrees. [Measure-preserving descent](../../solved-conjectures/research/lehmer-mahler-measure/alternating-composition-factors-and-the-degree-of-block-field-measures.md) · [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

Use the [independent alternating actions on the blocks of inverse pairs](../../solved-conjectures/research/lehmer-mahler-measure/independent-alternating-actions-on-all-blocks.md#the-signs-on-reciprocal-pairs). For sufficiently large i the inverse pairs form blocks of common size b≥5. One can orient the pairs so the splitting group contains pure alternating permutations on each individual block fixing all other oriented roots. In the even-sign case the cited theorem includes these pure permutations. In the constant-sign case choose the indicated halves. Over the product of the alternating groups the vector of flips on the blocks modulo the kernel of the unsigned action is a homomorphism to an abelian group, hence trivial by perfectness. Adjusting a lift by an element of that kernel gives the pure permutations.

Let T be any subset of roots of one such Pᵢ. In the rational multiplicative group modulo torsion,

    |T| ≤ [2b/(b−1)] rank(T) ≤ 3 rank(T).                                (1)

Keep one oriented vector vⱼ on each of the s distinct lines represented in T. Taking inverses preserves rank. On a block the linear map eⱼ↦vⱼ is equivariant for the pure alternating action. Its restriction to the subspace of coordinate sum zero is injective. Indeed the natural action on b letters is doubly transitive, so its rational augmentation representation is irreducible, and vⱼ−vₖ≠0 for distinct lines. For the irreducibility assertion, the complex permutation character has inner product two with itself and contains one copy of the constants. For any relation among the selected vectors, set omitted coefficients to zero, then subtract its average over the alternating group acting on one block. All outside vectors cancel. Injectivity forces the coefficients to be constant on that block. Hence at most one degree of freedom per fully selected block is possible for the relation coefficients. This gives rank at least s−s/b, while |T|≤2s.

For Salem sources (1) also has an elementary proof with factor two, independent of the block theorem. In a multiplicative relation between one representative from each inverse pair, apply an embedding sending any one chosen representative to the real Salem unit or its inverse. All other representatives then have modulus one. Taking absolute values forces that exponent to vanish. Repeat for each chosen pair.

## Counting roots even when few primes have a root

Let ρᵢ be the probability that an absolute Galois automorphism fixes some root of Pᵢ. For any finite conjugacy-stable catalogue fix a common place over p. Write Rₚ for the multiplicative rank, modulo torsion in characteristic zero, of labels reducing into Fₚ at orders at most p^(1−η). With prime means taken over X<p≤2X,

    limsup Eₚ Rₚ² ≤ Cη                                                    (2)

with a constant independent of the finite catalogue. In fact the [clipped divisor estimate (3)](counting-slow-multipliers-over-all-orders-below-a-power-of-the-prime.md#how-often-can-independent-units-all-have-small-orders) applies to every fixed rank threshold r because a fixed list has catalogue exponent zero. Its upper tail bound, weighted by 2r−1, is summable. For each catalogue the exact second-moment sum stops at its finite cardinality, so one may take the limsup termwise first. Bounding this finite sum by the universal convergent series proves (2).

If limsup ρᵢ>0, the Haar probability λ of infinitely many root hits is at least limsup ρᵢ, by taking the decreasing intersection of the unions of the tails. As Hᵢ→0, the [finite Chebotarev approximation and rank estimate](counting-slow-multipliers-over-all-orders-below-a-power-of-the-prime.md#applying-the-rank-estimate-to-small-binary-sums) give positive lower dyadic density of primes with J independent fixed roots of individual orders >p^(1−η) for every fixed J. For any prescribed H*>0 these can come from finitely many fixed sources with Hᵢ<H*: in that proof choose finite lists at ε<λ/4 and at a rank threshold large enough for the tail to cost less than λ/4.

It remains to handle ρᵢ→0. Work with a single fixed source Pᵢ and omit its ramified primes and the prime divisors of its discriminant. Let Fₚ be its number of roots in Fₚ, and let Uₚ,Vₚ count those respectively at orders ≤p^(1−η) and >p^(1−η). Counting at a single place identifies these with Frobenius-fixed algebraic roots. Transitivity and Burnside's lemma give Eₚ Fₚ→1 by Chebotarev. Likewise Pr(Fₚ>0)→ρᵢ. By (1), Uₚ≤3Rₚ, with Rₚ taken for this source. Hence

    limsup Eₚ Uₚ ≤ 3√(Cη ρᵢ).                                            (3)

This is Cauchy–Schwarz with the indicator of Fₚ>0. On the event that the high-order roots have rank <J, (1) gives Vₚ≤3(J−1), and Vₚ vanishes if Fₚ=0. The contribution of that event to Eₚ Fₚ is at most 3√(Cηρᵢ)+3(J−1)ρᵢ in the limsup. For all sufficiently large fixed i this is less than 1/2. Since Fₚ≤dᵢ, the lower dyadic density of primes with J independent high-order roots is at least 1/(2dᵢ). This holds for any fixed J and arbitrarily small fixed H*. The density bound depends on η and H*.

In both cases the finite list consists of units α with H(α)<H*. Their reductions z satisfy |Sₙ(z)|≤exp(nH(α)+O_α(ln(2n))) by counting algebraic integers in the box of their archimedean embeddings. Taking H* sufficiently small gives |Sₙ(z)|≤p^δ. Thus failure of Lehmer already contradicts 2. For a sequence of Salem numbers tending to one, the elementary inverse-pair argument gives the same conclusion without any hypothesis on the Galois actions.

## Many multipliers of the same high order

Fix δ,η and choose H*<δ ln(2)/4. From the preceding proof take a fixed finite list of such units and a set of lower dyadic proportion σ>0 on which some listed reduction z has order q>p^(1−η). For large m each listed unit α satisfies

    ln |Sₘ(α)| ≤ (δ ln 2/2) m            for all m≥m₀,

where m₀ can be chosen for the entire finite list, by the archimedean count. Fix 0<a<min(1/4,1/(2m₀)). For b≤a n coprime to q let y be the unique b-th root of z in the group of order q. It is a generator of that group. Split the n binary positions modulo b. Each class contributes a dilated binary sum in z of length at most ⌈n/b⌉. Thus

    ln |Sₙ(y)| ≤ b ln |S_{⌈n/b⌉}(α)|
              ≤ (δ ln 2/2)(n+b) < δ ln p

for large p. Distinct b in this range give distinct y since they have distinct inverses modulo q and q≫n.

There are ≫n available b on a subset of positive lower density. To see this let L be large and fixed and c_L=∏_{ℓ≤L}(1−1/ℓ) over primes. The prime mean of ∑_{ℓ|p−1, ℓ>L}1/ℓ is O(1/L) in the limsup, by Brun–Titchmarsh up to √X and the pointwise contribution O(1/√X) above. Choose L so that the upper proportion with this sum greater than c_L/4 is less than σ/2; here c_L is of order 1/ln L. Among integers b≤B, at least c_L B−O_L(1) avoid every prime ≤L by periodicity. Of these at most B∑_{ℓ|p−1, ℓ>L}1/ℓ have a larger common prime with p−1. On the retained primes at least (c_L/2)B of the b≤B are coprime to p−1 for every sufficiently large B, hence coprime to q. Apply at B=⌊a n⌋. This proves the claimed lower bound at a single exact order, completing 3⇒1.

## A direct proof with a finite list, also at completely split primes

Fix any finite Galois extension E of Q in advance. The positive lower-density conclusion under failure still holds when the primes must split completely in E. Here is a finite-list proof which also gives a root-count interpretation of the order estimate.

Let a=1/[E:Q]. For any finite catalogue, the limsup of the mean of its low-order rank conditional on these primes is ≤√(Cη/a), by (2) and Cauchy–Schwarz. Write this bound as M. Fix H*>0 and J, then choose an integer k>3M+3J+1. Select k reduced sources of measure Hᵢ<H* in succession, with |A_b| at each new source greater than the degree of the compositum of the preceding splitting fields and E. This is possible because b tends to infinity. Each pure alternating group on a new block acts trivially on the intersection of its splitting field with the preceding compositum. A homomorphism from the simple group A_b into the Galois group of that intersection must be trivial by its order. Each block permutation therefore extends to the joint compositum while fixing all predecessors.

It follows that (1), with factor 3, holds for every subset of the combined roots of all k sources. From each source keep at most b−1 selected inverse-pair representatives per block, deleting at most a fraction 1/b of the represented lines. These retained vectors are jointly independent. In any relation consider its last represented source, apply the averaging argument in (1) to each block using permutations fixing all earlier terms, and use the omitted coordinate to force every coefficient on the block to vanish. Descend to the earlier sources. This proves joint independence, and hence the claimed factor 3 after restoring multiplicities.

The conditional Chebotarev mean number of degree-one roots is at least one per source. Indeed averaging over the normal subgroup fixing E counts its orbits on those roots by Burnside. The mean number of all low-order roots together is at most 3M in the limsup. Thus the conditional mean number of high-order roots is at least k−3M in the liminf. A prime with high-order rank <J contributes at most 3(J−1) of those roots. The number at any prime is at most ∑dᵢ. Consequently the conditional lower dyadic proportion of primes supplying J independent high-order roots is at least (k−3M−3(J−1))/∑dᵢ>0. This gives positive absolute lower density for the required finite list. The inverse-power count above applies on this set too. With E=Q this proof establishes all three equivalences directly.

## One sector of the spectral transform

For each x define Xₓ(u)=∑_{0≤j<n}cos(2πuxʲ/p) and Zₓ(w)=p⁻¹∑_{u mod p} exp(w Xₓ(u)). Fix any 0<v<1 and let Kₓ(r) count its complex zeros in the sector |Re w|<v|w| and annulus (a/B)r≤|w|≤r, with a,B the constants of the [annular counting theorem, (19)](annular-zero-counts-for-the-transform-of-the-power-cayley-spectrum.md#one-fixed-annulus-already-suffices). Here the zeros are those of the spectral transform of the additive walk with steps ±xʲ. With b the largest number of original sites with distinct binary subset sums and β=b/n, equation (19) gives Kₓ(r)/(nr)≤C r/β and Kₓ(r)/(nr)≥c₀ when r≥Dᵥβ.

At any fixed η the conjecture is therefore also equivalent to the following finite count. For some fixed r>0, on a set of primes of density one the maximum over q>p^(1−η) of the number of order-q multipliers x for which Kₓ(r)≥c₀nr is o(ln p). Under Lehmer, assertion 2 gives β bounded below by a fixed positive constant on the tested orders. Indeed the binary Sauer bound |Sₙ(x)|≤∑_{i≤b} binom(n,i) forces that conclusion. Choose r small enough for Kₓ(r)<c₀nr. Conversely, if Lehmer fails, for each prescribed r choose δ sufficiently small. The c ln p multipliers of one order all satisfy b ln 2≤ln |Sₙ(x)|≤δ ln p, hence β≤δ. Taking δ<r/Dᵥ forces Kₓ(r)≥c₀nr at every one of those multipliers. All zeros in this test lie in one fixed bounded annulus.
