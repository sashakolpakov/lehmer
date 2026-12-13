# Clearing small index primes without losing the number of binary generators

Write n=⌈log₂p⌉. Suppose that for fixed δ,η>0, η<1, there is a finite list of nontorsion algebraic units α with log Mahler measure <δ ln(2)/4, and a proportion at least σ>0 in each sufficiently large prime dyad has a reduction z of one of these units of order q>p^(1−η). This is known under failure of Lehmer, by a [finite-list first moment](testing-lehmer-only-at-orders-above-any-fixed-power-of-the-prime.md#a-direct-proof-with-a-finite-list-also-at-completely-split-primes).

There are constants a,c,σ′>0 such that on a proportion ≥σ′ of every sufficiently large dyad, at least c ln p distinct y have one and the same exact order Q>p^(1−η), satisfy |S_n(y)|≤p^δ, and have squarefree index (p−1)/Q with every prime divisor greater than (ln p)^a. The constant a in this elementary transfer can be chosen as a sufficiently small absolute multiple of σ. The index one also qualifies.

Put Y=(2ln X)^a on X<p≤2X. First restrict to primes with

    (p−1)_(≤Y) ≤ √ln X,                                                        (1)

where the subscript retains all powers of primes ≤Y. To see that this costs at most σ/4 of the dyad, the mean log contribution of the distinct ℓ≤Y is ≪ln(2Y), by dyadic Brun–Titchmarsh and Σ_{ℓ≤Y}ln ℓ/(ℓ−1)≪ln(2Y). First discard a fraction <σ/8 so that the entire squarefull part of p−1 is bounded by some fixed constant. Indeed, ℓ²|p−1 for some ℓ>L costs ≪Σ_{ℓ>L}ℓ⁻²+o(1): for ℓ≤X^{1/4} apply Brun–Titchmarsh at ℓ²; larger ℓ cost O(X^{3/4}+√X) integers before division by the dyadic prime count. For the finitely many remaining primes, the event ℓ^j|p−1 has limiting frequency 1/φ(ℓ^j), allowing a simultaneous fixed cap on all exponents. The logarithm of the discarded repeated factors is then bounded on the retained primes; apply Markov to the distinct factors and choose a small in terms of σ. In particular every repeated prime of p−1 lies below Y at retained sufficiently large primes.

One can make a further deletion costing <σ/4 so that, simultaneously for every sufficiently large integer b₀, at least c₁ b₀ integers b≤b₀ are coprime to p−1, and φ(p−1)/(p−1)≥c₁ for some fixed c₁>0. Choose a fixed L large, with c_L=∏_{ℓ≤L}(1−1/ℓ). The mean of Σ_{ℓ|p−1,ℓ>L}1/ℓ is O(1/L), by Brun–Titchmarsh until √X and the pointwise O(1/√X) above. Select a tail bound c_L/4 by Markov. Periodicity supplies at least c_L b₀−O_L(1) integers avoiding the smaller primes, and the remaining disqualifications cost at most c_L b₀/4. Taking b₀→∞ for each fixed p also gives the torus density φ(p−1)/(p−1)≥c₁. All deletions apply to the original positive-proportion set, even if its choice of q depends on p. [The inverse-power count before modifying the order](testing-lehmer-only-at-orders-above-any-fixed-power-of-the-prime.md#many-multipliers-of-the-same-high-order).

Let I=(p−1)/q, U=I_(≤Y), and Q=qU. The new index I/U is squarefree and Y-rough. For any b coprime to p−1, the number of generators y of the unique subgroup of order Q satisfying y^(Ub)=z is

    φ(Q)/φ(q) = U ∏_{ℓ|U, ℓ∤q}(1−1/ℓ) ≥ c₁ U.                              (2)

Indeed the Uth power maps generators of the group of order Q onto the generators of its order-q subgroup with uniform fiber. This follows equivalently from the surjectivity of (ℤ/Q)×→(ℤ/q)×. Raising to b permutes those generators. The fibers for different b<q are disjoint because y^U has exact order q.

By the fixed native support estimate there is m₀ such that ln |S_m(α)|≤(δ ln 2/2)m for every listed α and m≥m₀. Take b₀=⌊n/(4m₀ U)⌋. Since U≤√ln X, b₀ tends to infinity uniformly and is less than q. For each y counted in (2), split the original n sites by residues modulo Ub. Every lane is a dilate of a z-word of length at most ⌈n/(Ub)⌉, and the padded common length is ≥m₀. Therefore

    ln |S_n(y)| ≤ (δ ln 2/2)(n+Ub) < δ ln p

for large p. Multiplying at least c₁ b₀ admissible b by at least c₁ U generators per b proves the required count. The factor U in (2) permits an unbounded smooth part at the outset.

The same fiber proof needs only that the actual smooth index U leave n/U→∞, plus the stated coprime density and absence of repeated primes above Y in the index. Requiring the entire smooth part of p−1 to satisfy (1) cannot, by itself, furnish positive density if Y grows faster than every fixed power of ln p. In fact take any fixed A>1. On a dyad with Y≥(ln X)^A, condition (1) excludes all prime divisors of p−1 in (ln X,(ln X)^A]. For fixed j the jth factorial divisor sum over distinct primes of this band has prime mean tending to (ln A)^j: every product is at most (ln X)^{Aj}, and Siegel–Walfisz at a sufficiently high fixed accuracy gives the main terms 1/φ(product) with negligible total error. The reciprocal sum tends to ln A, and repeated coordinates contribute o(1). Bonferroni then gives limiting proportion 1/A for avoiding the entire band. Letting A→∞ proves the density-zero claim. This obstruction concerns the use of p−1 as an upper bound for the individual index. [Prime distribution at polylogarithmic moduli](https://warwick.ac.uk/fac/sci/maths/people/staff/harper/elementarymethodsnotes2.pdf#page=11).
