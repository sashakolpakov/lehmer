# Which mixed sums of the two slow power grids can themselves be slow?

Fix `0<δ<1/2`, put `n=⌈log₂p⌉`, and let `u<v` be the first two primes above `√n`. Write `P=uv=(1+o(1))n>n`. On a density-one set of primes consider every `g` of order greater than `√p/ln p` for which `x=gᵘ` and `y=gᵛ` both have at most `p^δ` binary sums of width `n`.

Use the rectangular grid `xⁱyʲ` with `0≤i<v`, `0≤j<u`. An integer coefficient matrix is mixed when it has a nonzero coefficient at some `i>0` and a nonzero coefficient at some `j>0`; one occupied site may meet both conditions. For any prescribed `k(n)=o(n)`, every mixed sum `z=Σ cᵢⱼ xⁱyʲ` of total absolute coefficient weight at most `k(n)` satisfies

    Pr(two independent fair binary words of length n agree at z)
       ≤ p^(−1+o(1)),                    |Sₙ(z)| ≥ p^(1−o(1)).          (1)

For fixed `0<b<1/2`, every mixed Boolean sum with at most `bP` occupied sites satisfies the collision bound `p^(−1+H₂(b)+o(1))`, where `H₂(b)=−b log₂ b−(1−b)log₂(1−b)`. Thus a mixed subset with at most `p^ε` output sums, for fixed `0<ε<1`, occupies at least `(H₂⁻¹(1−ε)−o(1))P` sites, with the inverse taken on the increasing branch. The error terms are uniform over the pairs and matrices; the density-one set may depend on the fixed parameters.

## Intermediate fields of the two radicals

Use the [short catalogue and simultaneous reduction](additive-sums-at-every-pair-of-slow-prescribed-powers.md#the-catalogue-for-the-pair). The lifts are `α=θᵘ, β=θᵛ` at the marked prime, with `γ=θᴾ`, `K=ℚ(γ)`, and `E=K(θ)` of degree `P` over `K`. They are nontorsion units, `D=deg γ<n/v`, and `H(γ)≤(ln n)/2`. Over each dyad there are only `exp(O(√n))` choices of `θ`, including conjugates.

Set `L=ℚᵃᵇ(γ)`. Then `[L(α):L]=v` and `[L(β):L]=u` for large `n`. Indeed `L` contains the `v`-th roots of unity, so adjoining `α` gives a cyclic extension of degree one or `v`. If `α∈L`, its degree `Dα` over `ℚᵃᵇ` satisfies `Dα≤D`, whence

    Dα h(α) ≤ D h(γ)/v = H(γ)/v ≤ (ln n)/(2v).

The [Amoroso–Zannier relative Dobrowolski theorem](https://www.numdam.org/item/ASNSP_2000_4_29_3_711_0/) bounds the same left side below by `c/ln¹³(2Dα)` for nontorsion `α`. One can choose a finite cyclotomic field over which its degree has attained its minimum. Since `Dα<n` and `v>√n`, these bounds contradict each other. The argument for `β` uses `u>√n`. Hence `[L(θ):L]` is divisible by both `u,v` and equals `P`. Its group acts by all maps `θ↦ζθ` with `ζᴾ=1`.

For `z=Σ_{j<P}zⱼθʲ∈E` with coefficients in `K` and indices starting at zero, put `d=gcd(P,{j:zⱼ≠0})`, taking `d=P` on empty support. Then

    [K(z):K] = P/d,                    K(z)=K(θᵈ).                    (2)

Indeed the powers remain a basis over `L`, and the subgroup fixing `z` has size `d`. This gives `[L(z):L]=P/d`. Since `z∈K(θᵈ)`, of degree at most `P/d` over `K`, both equalities follow. By the primitive element theorem the only intermediate fields strictly between `K` and `E` are `K(α)` and `K(β)`.

## Sparse sums on the original grid

In the rectangle the exponents `ui+vj` are all distinct modulo `P`, by reduction modulo `v` and `u`. On reducing them to the indicated basis, one multiplies each nonzero coefficient by a power of `γ`. Thus a mixed matrix occupies some index not divisible by `v` and some index not divisible by `u`. Its sum has full relative degree by (2), so every native binary word of width `n<P` is injective.

The number of integer matrices of absolute weight at most `k=o(n)` is `exp(o(n))`: with `h` occupied sites, there are at most `binom(P,h)2^h binom(k,h)` choices of supports, signs and positive absolute values. The native sum is represented by an integer polynomial in `θ` of degree less than `2P` and coefficient norm at most `k`. Upon substitution into a nonzero signed difference of two binary words, the resulting polynomial has degree `O(nP)` and logarithm of its coefficient norm at most `O(n ln(2+k))`. Its value is nonzero, and the log of its absolute norm is polynomially bounded in `n`. The uniform fair-pair norm sieve in the linked note proves (1).

For Boolean matrices with at most `bP` ones the test count is at most `2^(P H₂(b))=p^(H₂(b)+o(1))`. Summing the expected extra collision probabilities over all candidate matrices and labels therefore costs at most `X^(H₂(b)+o(1))` across the primes of a dyad `(X,2X]`. Markov gives the stated bound outside a density-zero set. For the necessary density of a slow mixed subset, apply the bound successively at fixed rational `b` below `H₂⁻¹(1−ε)` and diagonalize. This excludes sparse mixed outputs from the slow set, while the two pure axis fields still allow slow outputs.
