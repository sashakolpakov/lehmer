# How much entropy one-site shifts of frozen binary blocks retain

Fix a prime $p$, a multiplier $`x\in\mathbb F_p\setminus\{0,1\}`$, and a width $n$. Let $h_n$ be the Shannon entropy in nats of the ordinary sum of independent fair bits on $1,x,\ldots,x^{n-1}$. Take $k$ consecutive slots of $b+1$ positions each, where $k(b+1)\le n$ and $b\ge1$. In each slot independently generate a fair binary word of length $b$ and freeze it. One free bit now places the frozen word flush left or flush right. Each resulting sum uses distinct positions of the original word.

Let $Q$ be the conditional probability, given the frozen words, that two independent fair choices of the $k$ offsets have the same sum. Put $t=bh_n/[4(2n-1)]$. At every multiplier as above,

```math
            \mathbb E Q\le\left(\frac{1+e^{-t}}{2}\right)^k .
                                                               \tag{1}
```

In particular, take $1\le k\le n/2$ and $b=\lfloor n/k\rfloor-1$. With probability at least $1-e^{-c\min(k,h_n)}$ over the frozen words, the offsets retain at least $c\min(k,h_n)$ nats of collision entropy, and hence at least this much Shannon entropy. Here $c>0$ is absolute. For $k\to\infty$ and $k=o(h_n)$ the conditional collision entropy is $(1-o(1))k\ln2$ with probability tending to one.

## Counting collisions of the offsets

Write $T_i$ for the value of the frozen word in slot $0\le i<k$, before accounting for its position. Moving it one place changes its value by $(x-1)x^{i(b+1)}T_i$. For two prescribed offset vectors differing on $I$, equality of their outputs requires

```math
                  \sum_{i\in I} e_i x^{i(b+1)} T_i=0,
                         \qquad e_i\in\{-1,1\}.
```

Complementing the bits in every negatively signed block translates this random sum into an ordinary fair sum on a mask of $b|I|$ sites. Any mask $M\subseteq[0,n)$ has collision entropy at least $|M|h_n/[2(2n-1)]$. Indeed Shannon entropy of a sum of independent inputs is submodular in its selected sites. The $2n-1$ translates of $M$ intersecting the full interval, counting the empty intersections in this list of shifts, cover each site $|M|$ times. Translation preserves the mask entropy and restriction can only lower it. The fair binary information bound gives collision entropy at least half of Shannon entropy. The largest point probability is at most the square root of the collision probability. Applying these estimates at the target obtained by complementation bounds the probability of the displayed equality by $e^{-t|I|}$. [Mask inequality and entropy comparison](../2026-12-09/fair-collision-growth-on-every-mask-in-the-multiplicative-order-band.md)

For two independent fair offsets per slot, $|I|$ has law $\mathrm{Bin}(k,1/2)$. Averaging proves (1). Put $B=k\ln[2/(1+e^{-t})]$. Markov's inequality gives $-\ln Q\ge B-u$ outside probability $e^{-u}$. With the stated choice of $b$ we have $b\ge n/(3k)$ and $B\gg\min(k,h_n)$. Taking $u=B/2$ gives the first probability statement. For $k=o(h_n)$ take $u=\sqrt{k}$. These estimates also hold for offsets zero and $s$ in slots of length $b+s$ whenever $x^s\ne1$, since the common factor in the difference is then $x^s-1$. The denominator $2n-1$ still uses the full physical interval.

## How many independent moves can be kept

For sufficiently large $h_n$, choose $k=\lfloor h_n/2\rfloor$. With probability $1-e^{-c h_n}$ the offsets give $\exp(c h_n)$ distinct sums. One can then keep at least $c' h_n$ of the slots and vary their offsets independently with every resulting sum different. Indeed the lexicographically first offset vector for each endpoint forms a family of binary words. On any set shattered by this family all subset sums of the corresponding move differences are distinct. A restriction of a lexicographically first representative is itself lexicographically first for its restricted sum, by replacing the restricted bits otherwise. The Sauer–Shelah inequality now gives a shattered set of the claimed size since the family has $\exp(c h_n)$ words on at most $h_n/2$ slots. [Dissociation from the size of a binary support](../../solved-conjectures/research/lehmer-mahler-measure/binary-subset-sums-on-arbitrary-masks-of-geometric-powers.md#support-size-and-dissociation)

If every slot must be kept, the probability of **any** collision is at most $(1+2e^{-t})^k-1$. Sum the previous fixed-sign estimate over all nonzero signed offset differences. Hence $t-\ln k\to\infty$ suffices for full decoding with probability tending to one. Empty frozen words impose a real restriction here. At $x=2$ with $2^{k(b+1)}\le p$, ordinary binary notation separates every word in the slots. The number of slots where the two offsets agree is exactly $Z\sim\mathrm{Bin}(k,2^{-b})$. Conditional on the templates the collision entropy is $(k-Z)\ln2$, and the probability of full decoding is exactly $(1-2^{-b})^k$. This puts its transition at $b=\log_2 k+O(1)$ for this injective source.

For fixed $b$, positive ordinary support exponent and positive conditional entropy per offset with probability tending to one are equivalent along any sequence of logarithmic widths, using $k=\lfloor n/(b+1)\rfloor$. The forward direction follows since exponential ordinary support gives a dissociated set of linearly many original sites by the same Sauer–Shelah argument. Its independent fair bits give linear ordinary Shannon entropy by conditioning on the remaining bits. The reverse direction holds for each individual layout because its outputs belong to the ordinary support. Thus a uniform positive exponent in this shift experiment would imply the usual prime-field growth criterion. The estimate (1) transfers the entropy actually available at the multiplier. [Prime-field support criterion](../../solved-conjectures/research/lehmer-mahler-measure/lifting-small-binary-supports-at-logarithmic-width-at-every-prime.md#consequence-for-the-gap)

## A bound uniform over every nonempty frozen pattern

There is a complementary estimate with a fixed prime and arbitrary templates. The number of multipliers $x\ne0,1$ admitting **any** nonempty template in each slot for which the offsets collide is at most

```math
            \frac{k(b+1)}{2}\left[(2^{b+1}-1)^k-1\right].       \tag{2}
```

The difference polynomial after removing the factor $X-1$ has, in each slot, either all zeros or a nonempty binary word of either sign on its first $b$ sites. This gives exactly $1+2(2^b-1)$ choices. If any offset changes, the resulting polynomial is nonzero by disjointness and nonemptiness. Each polynomial has fewer than $k(b+1)$ roots and the two global signs give the same roots. This proves (2), including when different signed polynomials share roots.

For $k(b+1)\le\lceil\log_2 p\rceil$ the exceptional fraction is $O(n(1-2^{-b-1})^k)$ at natural width $n=\lceil\log_2p\rceil$. With fixed $b$ and maximal $k$, this saves a fixed power of $p$. Even for growing $b$ it tends to zero if $k2^{-b-1}-\ln n\to\infty$. On every other multiplier all nonempty choices of templates work simultaneously, including choices made after inspecting the multiplier.

Earlier block decoding bounds use random geometric offsets to recover the values of independently drawn endpoints. Here those endpoint words are frozen and the information to recover consists of the placements themselves. A separate construction chooses complementary patterns on pooled pairs of sites at fixed algebraic sources. Equations (1) and (2) apply to consecutive slots at an individual prime. [Decoding shifted endpoints](../2026-12-09/decoding-many-geometrically-shifted-blocks-at-the-single-block-entropy-scale.md) · [Complementary patterns on pooled pairs](how-many-fair-bits-a-tiling-of-the-original-power-word-needs.md)
