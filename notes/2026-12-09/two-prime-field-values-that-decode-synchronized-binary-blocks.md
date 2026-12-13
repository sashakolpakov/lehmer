# Two prime-field values that decode synchronized binary blocks

Keep the hypotheses and good primes of [the two-word product estimate, (4)](when-sums-of-independent-products-of-two-slow-binary-words-mix.md#one-fair-tape-at-each-multiplier). Two independent ordinary fair n-site words at x=gᵘ and y=gᵛ have complete bit string W of length 2n. Let t=⌊n/v⌋ and denote their disjoint v-site and u-site physical block contributions by Aᵢ and Bᵢ for i<t. Write J=Σᵢ AᵢBᵢ. Given the two bit strings form the following polynomial over the actual prime field:

    F_W(Z)=Σ_{i<t} Zⁱ AᵢBᵢ + Σ_{j<k} Z^{t+j} Cⱼ.

Here C₀,…,Cₖ₋₁ are the original single-site contributions not used in those t pairs, taken in a fixed order. A known erased position may instead be omitted from the polynomial. All the coefficients together use exactly the two original words. We use comparison of polynomials before specialization, so the assignment of a separate power to every singleton is part of this definition. The degree is at most 3n. The first field observation J always uses just the synchronized pairs.

Let Z be a public seed independent of W. It may be uniform in the field, or the difference of two independent J statistics on fresh pairs of the same ordinary words. The latter seed uses four additional n-site words only in its generation. For all but exp(−c√n) of its probability, the following hold.

* The pair (J,F_W(Z)) leaves at most C√n of conditional Shannon entropy about the full W, in natural logarithms.
* If the last ⌈K√n⌉ designated physical bits are available as side information, the same pair decodes the whole W with error at most exp(−c√n), for a sufficiently large absolute K. The designated bits may, for example, be the final bits of the x-word. Equivalently those positions may be fixed and the corresponding contributions omitted when encoding the other bits, provided they lie outside the synchronized pairs used below.

The two statements may use different fixed numbers of final synchronized pairs. The first requires no side information. In particular, writing U,V for the original full endpoint values, the conditional entropy of the pair of observations given U,V at each good seed is at least

    2n ln 2 − ln|Sₙ(x)| − ln|Sₙ(y)| − C√n.                            (1)

The measurements use the individual input blocks and the remaining bits, as well as one shared specialization. The lower bound quantifies the information about these bits that the ordinary endpoint values discard.

## Detecting different polynomials over the prime field

At a given position i all native unshifted block products have the form a b, where a=Σ_{j<v} eⱼ αʲ and b=Σ_{j<u} fⱼ βʲ, with Boolean coordinates. The αʲβˡ form the full tensor basis over the common field. Each nonzero outer product of two Boolean vectors determines both vectors: its nonzero rows and columns are their supports. In particular at each native label all nonzero pairs have different product values and are distinct from zero. This conclusion persists at every place of every tested mark after discarding only exp(O(√n)) primes per dyad. Indeed there are at most 2^{2(u+v)} pair comparisons and exp(O(√n)) labels. A nonzero difference of block products is an integral polynomial in θ of degree O(uv) and coefficient ℓ¹ norm at most 2uv, so its log absolute norm is polynomial in n by the degree and measure bounds for the catalogue. All physical shifts multiply each product at position i by the same nonzero (g^{uv})^{2i}.

Call a bit string good if no paired block in either tape is the zero bit vector. Failure probability is at most t(2^{-u}+2^{-v}). On good strings the coefficient vector of F_W determines all its paired blocks, and its distinct singleton coefficients individually determine the rest of the bits. Thus distinct good strings give distinct polynomials in the actual field.

The seed law has maximal atom at most exp(C₀√n)/p: this is immediate for uniform Z, and for a difference of two independent J it is exactly the collision bound for J, by Cauchy–Schwarz. For each pair of distinct good strings the chance of equality after specializing F_W at Z is therefore at most 3n exp(C₀√n)/p by the field root bound.

## Residual entropy and decoding

Let W,W′ be independent conditioned on being good. This conditioning leaves a uniform law on a set of size M=(1−exp(−Ω(√n)))2^{2n}, where the notation for its size allows a still smaller rejection probability. The collision bound Pr(J=J′)≤exp(C₁√n)/p survives conditioning on both good events by division by their joint probability. Since the seed is independent, the average over Z of the collision probability of the two observations on conditioned good strings is at most

    1/M + exp(C₂√n)/p².                                                 (2)

For different strings, first require equality of J; on those pairs apply the preceding separate-polynomial root bound. The diagonal probability is 1/M. Markov increases C₂ by an absolute constant and gives (2) at each seed outside probability exp(−c√n). The Shannon entropy of the pair there is at least 2 ln p−C√n, by its collision entropy. Since n=⌈log₂p⌉, this leaves at most C√n of the original 2n ln 2 in the good strings. Reintroducing the rejected strings costs at most ln 2+2n ln 2 times their rejection probability, with the ln 2 term counted once. Conditioning on U,V now proves (1).

For decoding take s=t−k₀ in place of t for a sufficiently large fixed integer k₀, treating all the other positions as singleton coefficients before erasure. The proof of the full-width bound for J in the linked note still gives exp(C₁√n)/p, with an absolute C₁ independent of fixed k₀ once n is sufficiently large depending on it. Indeed the squared error (4(v−√n)+2+2k₀)² is o(√n(v−√n)) for every fixed k₀, hence the rank exponent is at least n; the same uniform norm sieve was applied to every s≤t. Choose K with K ln 2>C₂+4 and k₀>K+2, so all designated last ⌈K√n⌉ x-bits lie outside these s blocks. Conditional on any values of the designated bits, the other bits and the first J remain independent of those fixed values. Omit the designated positions from F_W, and restrict the decoder to good strings of the remaining bits. There are at most M₁=2^{2n−⌈K√n⌉} such candidates. The expected number of other good candidates with both observations matching a random good candidate is at most M₁ exp(C₂√n)/p², via the off-diagonal part of (2) on these remaining good strings. Since 2^n<2p, this is exp(−Ω(√n)). Markov over the public seed and the unconditional probability of a zero paired block yield the claimed error. The remaining-strings problem and the decoder are identical for every setting of the omitted bits.
