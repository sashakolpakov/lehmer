# Additive sums at every pair of slow prescribed powers

Fix `0<δ<1/2` and a prescribed bound `V=p^{o(1)}`. Write `n=⌈log₂p⌉` and let `u<v` be the first two primes above `√n`. Suppose `ord(g)>√p/ln p` and both sets `A=Sₙ(gᵘ)`, `B=Sₙ(gᵛ)` have size at most `p^δ`. The following conclusions hold on density-one primes simultaneously for every such `g`. All implied errors are uniform over the indicated inputs.

1. At every `gᵗ` with `1≤t≤V` and `gcd(t,uv)=1`, and at every `c gᵘ+d gᵛ` with `1≤|c|,|d|≤V`, the ordinary fair binary word has collision probability at most `p^(−1+o(1))`, hence at least `p^(1−o(1))` distinct endpoints. This includes the adjacent ratio `g^(v−u)`, both signed sums, and all prime indices other than `u,v` in the tested range.
2. For `0≤r≤u`, `0≤s≤v` and `0≤h≤max(V,nu)` put

       C(r,s,h) = ∑_{i<r} gⁱ A + gʰ ∑_{j<s} gʲ B,

   where the indices start at zero and an empty sum is the singleton zero. Then

       ln |C(r,s,h)| = min(r ln|A| + s ln|B|, ln p) + o(ln p).          (1)

   With `h=nu` all the sites in these sums are distinct positions of one original binary word of width at most `n(u+v)`. In particular each single family expands with its full logarithmic contribution until it reaches the prime-field capacity. The support loss for just two sets can be bounded more precisely. With `E(A,D)` the number of ordered quadruples `a₁+d₁=a₂+d₂`,

       E(A,gʰB) ≤ (1+o(1)) 2 |A||B| min(|A|^(1/v),|B|^(1/u)).         (2)

   The factor two allows the longer of the two adjacent lane lengths. Thus if respective translates of `A` and `gʰB` lie in one generalized arithmetic progression of rank `k` and box volume `L max(|A|,|B|)`, then

       k ln 2 + ln L ≥ ln min(|A|,|B|)
                      − min(ln|A|/v,ln|B|/u) − O(1).                  (3)

## The catalogue for the pair

Use the [common-unit theorem for the two prescribed powers](two-and-three-prescribed-prime-powers-at-the-square-root-of-the-word-length.md#a-common-unit-and-the-exact-degrees-of-its-radicals). It supplies integral unit labels `α,β` reducing to `gᵘ,gᵛ` at the same place, with `αᵛ=βᵘ=γ`, relative degrees `v,u` over `K=ℚ(γ)`, and `deg α,deg β<n`, `H(α)=H(β)=H(γ)≤(ln n)/2`. The unit `γ` is nontorsion. Each label is a root of a nonzero signed word of width `n`. Writing such a word at `α` in residue classes modulo `v` and using its power basis over `K` gives at least one nonzero signed polynomial of degree at most `⌊(n−1)/v⌋` vanishing at `γ`. Hence over an entire dyad the possible `γ`, including all conjugates, number only `exp(O(√n))`.

Choose integers `a,b` with `au+bv=1` and put `θ=αᵃβᵇ`. Then `θᵘ=α`, `θᵛ=β`, `θ^(uv)=γ`, and `θ` reduces to `g`. The relative degree over `K` is divisible by both `u` and `v` and is at most `uv`, so it equals `uv`. In particular all the `uv` roots of `T^(uv)−γ` give its relative conjugates. Over the dyad these labels `θ` still number `exp(O(√n))`; their degrees are `O(n^{3/2})` and `H(θ)=H(γ)`.

Here is the uniform reduction argument used below. For two distinct native values represented by integral polynomials in `θ` of degree and coefficient log-norm bounded by `p^{o(1)}`, their difference has nonzero integer norm of log absolute value `p^{o(1)}`. It can collide at a reduction of that label at only `p^{o(1)}` primes of the dyad. All degree and coefficient bounds may be taken at the dyadic maximum of `n,V`; there are at most two possible widths. For any prescribed list of `p^{o(1)}` tests and labels, take independently sampled representatives in each test with a distribution determined in characteristic zero. Averaging the norm bound for pairs of distinct native values, and summing it over the test list, bounds by `p^{o(1)}` the sum over dyadic primes of the maximum probability of an extra collision at any tested reduction. Indeed the maximum for one label is at most the expectation of the indicator of a collision at some reduced root of that label. Markov gives an extra collision probability at most `p^(−1+o(1))` uniformly outside a density-zero set of primes. In particular for uniform distinct native values on a support of size `N`, the reduced support size has log at least `min(ln N,ln p)−o(ln p)`, by Cauchy–Schwarz.

The sets at the two slow inputs preserve the entire native endpoint partitions. First the uniform-representative bound implies the corresponding native set has size at most `2p^δ` at every slow reduction (since `p^(−1+o(1))=o(p^{−δ})`). For the finite native sets of size at most `2(2X)^δ` compare all pairs of their representatives individually. This discards `X^{2δ+o(1)}` dyadic primes, and proves the assertion for the full range `δ<1/2`.

## Single outputs and mixed additive energy

For `(t,uv)=1` we have `K(θᵗ)=K(θ)` by Bézout. Extension of scalars gives `[ℚ(θᵗ):ℚ(γᵗ)]≥uv>n`. Consequently every binary word of width `n` is injectively represented at `θᵗ`. The first assertion follows by the norm estimate with fair binary words.

For the linear forms take a conjugate of `γ` of largest absolute value `R>1`. Since `D=deg γ<n/v`, [Dobrowolski's bound](https://doi.org/10.4064/aa-34-4-391-401) gives `ln R≥H(γ)/D≫1/(√n ln³(3n))`, with bounded degrees included. The corresponding conjugates of `θᵘ,θᵛ` have radii `R^(1/v),R^(1/u)`. As the full `uv`-th root varies, the relative angle of the two summands, including the signs, runs over a translate of the `uv`-grid since `(v−u,uv)=1`. Some pair therefore has angle at most `π/(uv)`. Projecting onto its angular bisector gives

    |c θᵘ+d θᵛ| ≥ cos(π/(2uv)) (|c|R^(1/v)+|d|R^(1/u)) > 2

at that embedding for all large `n`. The radial excess is at least a constant times `1/(n ln³(3n))`, whereas the cosine costs `O(n⁻²)` in relative size. At a conjugate of modulus above two, the largest differing binary digit dominates all previous digits. Every native word is again injective, and the norm argument is uniform over the coefficients. This is a specialization of the [general question about sums of slow inputs](binary-growth-at-sums-of-several-slow-multipliers.md); here the allowed input cutoff is fixed independently of the output error.

For (1) work first in the `uv`-element power basis of `θ` over `K`, indexing coordinates by residues of exponents. The set `θⁱ Sₙ(α)` occupies precisely the `v` coordinates congruent to `i mod u`. Those coordinate choices vary independently and are, up to nonzero scalars, the binary sets at `γ` of the corresponding lane lengths. Similarly `θ^(h+j) Sₙ(β)` occupies a whole residue class modulo `v`. Each row meets each column in one coordinate. Each row coordinate has at most `2 |A|^(1/v)` choices, since the two lane sizes differ by a factor at most two. The analogous column bound is `2|B|^(1/u)`. At a common coordinate the sumset has size at least the larger of its two sets. Consequently the native log size is at least

    r ln|A| + s ln|B| − rs (ln 2 + min(ln|A|/v,ln|B|/u)).             (4)

The row-only and column-only log sizes are exactly `r ln|A|` and `s ln|B|`. Also `ln|A|≫v ln n` and `ln|B|≫u ln n`: the distinct first `⌊n/v⌋` powers of the nontorsion `γ` alone give that many choices in each row coordinate. If either pure log size exceeds `ln p`, that pure part already suffices in (1). Otherwise `r/u,s/v=O(1/ln n)`, and the loss in (4) is `O(n/ln n)`. The uniform-representative reduction estimate gives (1) since there are `p^{o(1)}` choices of `r,s,h`. The opposite bound is the elementary cardinality upper bound. For `h=nu` the representations literally use sites `i+uk` followed by `nu+j+vk`, `0≤k<n`, distinct at all of the permitted shifts.

Finally, for the pair of a single row and a single column all nonshared coordinates in an additive quadruple must agree. At the common coordinate its additive energy divided by the product of its two sizes is at most the smaller size. This gives the right side of (2) natively without the `1+o(1)` factor. To pass to the prime field use independent uniform native row and column representatives to sample two sums; the native row and column sizes are the actual reduced sizes. Additional collision probability is `p^(−1+o(1))`. After multiplying by `(|A||B|)²`, this extra is `o(|A||B|)` as `2δ<1`. Cauchy–Schwarz and the box doubling bound give (3). The two original slow multipliers can still exist in the known fixed-source examples; the transverse expansion is a restriction on their joint additive structure.

## Recovering the sum from its two inputs

In fact `K(cα+dβ)=K(θ)` for every `c,d∈ℚ×` when `n` is large. The embeddings over `K` give all pairs `(αξ,βζ)`, where `ξᵛ=ζᵘ=1`. If two distinct pairs gave the same sum, both phases would have to change. Rearrangement would put

    θ^(v−u) = (c/d)(ξ₁−ξ₂)/(ζ₂−ζ₁)

in the maximal abelian extension of `ℚ`. The left side is nontorsion, but its absolute logarithmic Weil height is `(v−u)h(γ)/(uv)=O(ln(n)/√n)`. This contradicts the positive lower bound for nontorsion elements of an abelian number field. It follows that the sums have `uv` distinct conjugates over `K`. [Amoroso–Dvornicich, Theorem 1](https://doi.org/10.1006/jnth.1999.2451)

The first `n` powers of `cα+dβ` are therefore linearly independent over `K`. Their binary support has affine span of dimension `n` over `K`, as it contains zero and each of those powers. To enclose this support in a translate of the sum of `r` arbitrarily dilated copies of `K(α)` and `s` arbitrarily dilated copies of `K(β)` requires `rv+su≥n`. The scalars here may be any elements of `K(θ)`.

For monomial dilations, even the single power `(cα+dβ)^(n−1)` has a corresponding obstruction. Its binomial expansion uses `n` nonzero coordinates with exponents `v(n−1)+(u−v)i`, `0≤i<n`. They are distinct modulo `uv`. A union of `r` distinct row classes and `s` distinct column classes therefore needs `(u−r)(v−s)≤uv−n` to contain that one power. In the prime field this individual witness remains valid for any fixed total number `k` of terms with `kδ<1`: outside a density-zero set of primes, `(c gᵘ+d gᵛ)^(n−1)` has no expression as a sum of `k` terms of the form `m gʲ a` with `a∈A∪B`, `|m|,|j|≤V`. Here `1≤|c|,|d|≤V`. Indeed the proved exact partition identifies native input sets of size at most `2(2X)^δ`; form the differences from their native representatives with that size bound. The coordinate obstruction makes every tested difference nonzero for large `n`. There are `X^{kδ+o(1)}` tests over the entire dyad. Clearing any negative powers by a unit, their norm bounds discard `X^{kδ+o(1)}` prime characteristics. This explains a limitation of attempting to infer a uniform lower bound for either input by expressing the fast linear output using a bounded sum of their monomial dilations.
