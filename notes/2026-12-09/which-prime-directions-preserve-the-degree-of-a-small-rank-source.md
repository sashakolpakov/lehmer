# Which prime directions preserve the degree of a small-rank source?

Let α be a nontorsion algebraic unit of degree d with H=ln M(α). For n≥d put L=ln(n/d), and let b be the largest number of the first n power sites with distinct binary subset sums. Write c₁=1/(4√ln 2). At bounded H and L→∞,

    b/d ≥ (c₁−o(1))√L     if     exp(√(L ln 2))/ln ln(5d) → ∞.           (1)

The [earlier prime-direction bound](dissociated-original-sites-from-several-prime-directions.md) gives c₁/√3 without this size condition and c₁ if all powers preserve degree after a pure composition is removed. Equation (1) attains c₁ for arbitrary power degrees in the stated range.

## Choosing primes outside the roots of unity of the field

Put z=√(L ln 2), take r to be the largest power of two at most exp z, and set m=⌊√(L/ln 2)−4⌋. It suffices that at least m primes ℓ in [r,2r] have no primitive ℓ-th root of unity in ℚ(α). Indeed write Pα(T)=Pγ(Tᵘ) with u maximal and γ=αᵘ. Then [ℚ(α):ℚ(γ)]=u. The selected roots of unity are still absent from ℚ(γ), so every product of a subset of the selected primes preserves the degree of γ. At a first drop after a preserving product v, a full drop by a new prime ℓ would give γ^ℓ in ℚ(γ^(vℓ)), since ℓ is coprime to vφ(v), and would force another pure composition of Pγ. A smaller proper drop forces a primitive ℓ-th root in ℚ(γ) by the relative norm and Bézout's identity. The [first-drop proof](dissociated-original-sites-from-several-prime-directions.md#a-field-reduction-for-a-cube-of-distinct-primes) includes v=1.

For these m primes use γ immediately in the [cube entropy and original-site compression, (4)–(5)](dissociated-original-sites-from-several-prime-directions.md#information-shared-at-each-prime). The exponent u and field index u cancel in the physical width. The w=2ᵐd input positions for a leaf of stride t (a product of selected primes) are mapped to ut⌊i/u⌋+(i mod u), 0≤i<w, all below n since m ln(4r)≤L. The mean leaf entropy is at least d(1+m/2)ln r. Compression bounds it by b[ln r+ln(ew/b)] for b≤w. One may assume b≤d√L, else (1) already holds. These bounds force b≥d eventually, since the upper expression increases for b≤d. They give b/d≥(1+m/2)ln r/[ln r+m ln 2+1]=(c₁−o(1))√L.

Let F be the compositum of ℚ(ζℓ) for primes in this dyad with ζℓ∈ℚ(α). Its degree is the product of their ℓ−1. Over the abelian base F the [Amoroso–Zannier relative Dobrowolski theorem, Theorem 1.1](https://www.numdam.org/item/ASNSP_2000_4_29_3_711_0/) gives h(α)≥c/[j(ln(2j))¹³], j=[ℚ(α):F]. Thus

    ∏_{ζℓ∈ℚ(α), r≤ℓ≤2r}(ℓ−1) ≤ C H (ln(2d))¹³.                         (2)

This is the [archived bound for the cyclotomic part of a unit field](../../solved-conjectures/research/lehmer-mahler-measure/how-many-small-ramified-fields-represent-residues-at-one-prime.md). If the count of available primes fell below m, the prime number theorem would put the logarithm of the product in (2) above cr, since m=O(ln r). At bounded H this contradicts r/ln ln(5d)→∞. This proves (1).

## The original prime with and without an exceptional set

Fix C>0, set n=⌈C ln p⌉ and suppose b=o(n) at x with ordₚ(x)>Kb, where K is the absolute rank-sensitive lift cutoff. The [direct prime comparison](how-small-binary-rank-prevents-any-extra-return-at-the-original-prime.md#measuring-the-degree-at-the-given-mark) supplies a marked irreducible unit P, with H≪_C b/n and d≤3b, and compares each cube mask above to its actual prime image. When b≤d√L the surplus in the compression bound is o(d), since the lattice cutoff is at least a constant times n/b and w/d and r are exp(O(√L)). Thus (1) holds at x under the same size condition.

In particular suppose ξ=limsup b ln n/(n√ln ln n) is finite. Then L≥(1−o(1))ln ln n, so (1) applies at every sufficiently large prime of the sequence. Consequently

    d ≤ (1/c₁+o_C(1))b/√ln(n/b),       limsup d ln n/n ≤ ξ/c₁.           (3)

The same degree estimate applies to every nontorsion unit label of native n-site rank ≤b, by the native assertion and the finite-width rank-to-height bound. In the [scalar faithful window](how-small-binary-rank-prevents-any-extra-return-at-the-original-prime.md) and [inverse-pair uniqueness and joint window](when-an-inverse-pair-identifies-a-single-small-rank-source.md), one may replace c₀=c₁/√3 by c₁ in their finite-ξ conclusions. Their reflected norm and discriminant proofs use the constant only through (3). In particular at ξ<2c₁/C the mark has exactly one such native label and every binary word partition through width η(ln p)/H lifts to it for each fixed 0<η<1−Cξ/(2c₁). This holds at every sufficiently large prime satisfying the stated hypotheses.

Finally fix X→∞ and a positive integer bound B=B(X)=o(ln X). For all but

    X^{o(1)} + O_C((X/ln X) exp(−c R)),        R=½exp √[ln 2 · ln(⌈C ln X⌉/(3B))],     (4)

primes in (X,2X], the bound b/d≥(c₁−o_C(1))√L holds simultaneously at every eligible mark with b≤B, irrespective of the size of ln ln d. The error in the rank bound is uniform as ln(n/B)→∞. The [moving rank catalogue (6)](dissociated-original-sites-from-several-prime-directions.md#counting-small-rank-multipliers-at-a-prime-and-across-a-dyad) contains the selected polynomials over the O_C(1) widths, has size X^{o(1)}, and its members have d=O_C(ln X) and bounded H. Their log discriminants are O_C(ln X ln ln X) by the Vandermonde bound. Discarding divisors of these nonzero discriminants costs X^{o(1)} dyadic primes. Every marked field now has a degree-one prime above p by the power-basis index criterion. A primitive ℓ-th root in the field retains order ℓ in this residue field for ℓ≠p, so ℓ divides p−1.

It is enough to discard p for which some dyadic [r,2r], R≤r≤exp √[ln 2 · ln(⌈C ln(2X)⌉)], has fewer than m primes avoiding p−1. Here m≤2 ln r for large r. Then at least half of its ≍r/ln r primes divide p−1. There are exp(O(r/ln r)) subsets of these primes. A product q of at least half has φ(q)≥exp(cr) and q≤exp(O(r))=X^{o(1)} uniformly. The Brun–Titchmarsh inequality bounds the dyadic primes p≡1 mod q by O(X/[φ(q)ln X]). Thus one dyad costs O((X/ln X)exp(−c′r)), and summing over doubling r proves (4). This excludes a rank-to-degree ratio below (1) outside (4). It leaves open whether b itself must be a positive fraction of n.
