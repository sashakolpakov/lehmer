# How positive binary growth limits primitive representations of every target

Let $x$ be a nonzero element of a field, and let $b$ be the maximum number of positions among its first $n$ powers with all binary sums distinct. For $y\ne0$, let $R_t(y)$ count size-$`t`$ sets of distinct positions with assigned signs whose sum is $y$ and which contain no nonempty zero subsum with the assigned signs. The positions are unordered. There is an absolute constant $C$ such that

```math
 R_t(y)\le \left[C\frac{n}{b}\ln^2(2t)\right]^t.                 \tag{1}
```

The estimate holds at every width and multiplicative order, including for the original logarithmic width in each prime field. Anchoring a primitive zero relation at its first site gives (1) at target $-1$ and weight one less. When binary support is at least $e^{hn}$ for a fixed $h>0$, the rank fraction $b/n$ is bounded below in terms of $h$, by the binary Sauer bound. The only remaining growth in the base of (1) is logarithmic in the weight. A fixed nontorsion unit also has an exponential bound with a field-dependent base at every width. [Binary rank and support](../../solved-conjectures/research/lehmer-mahler-measure/growth-between-consecutive-layers-of-prime-cycle-subset-sums.md) · [Fixed-unit count independent of width](../2026-12-09/how-many-primitive-signed-sums-a-fixed-algebraic-unit-can-have.md)

## From many representations to one common target on a random mask

For $1<r<R_t(y)^{1/t}$ maximize $r^{|K|}$ times the number of representations containing $K$ over signed subsets $K$. A signed site records both its exponent and its sign. The empty core attains $R_t(y)>r^t$, while each full representation contributes just $r^t$. A maximizing core therefore leaves $s=t-|K|>0$ sites. The uniform distribution on the remainders has probability at most $r^{-|J|}$ of containing any prescribed set $J$ of signed sites, by maximality applied to $K\cup J$ for sites outside the core. Every remainder represents the same value $w$, obtained by subtracting the core reading from $y$. It is nonzero because the remainder is a nonempty subset of a nondegenerate representation.

Project this distribution to ordinary sites. For $j$ prescribed exponents, the probability that all occur is at most $(2/r)^j$ by summing over sign assignments. The spread lemma in its probability-measure form shows that an independent mask of density $z=C_0\ln(2t)/r$ contains an entire remainder with probability at least $0.9$, for an absolute $C_0$, when $z\le1$ and $r>2$. It applies with rank bound $\max(2,s)$, including $s=1$. The cases $r\le2$ or $z>1$ give (1) directly by relaxing the constant. [Mossel, Niles-Weed, Sun and Zadik, Theorem 1.2](https://arxiv.org/abs/2209.11347)

Take a Bernoulli-$`z`$ mask on $0,\ldots,2n-2$ and a set $B$ of $b$ dissociated sites in the original window. For each $i\in B$ the translated mask on $i+[0,n)$ has the same marginal law. It thus contains a signed representation of $wx^i$ of size $s$ with probability at least $0.9$. The expected number of missed targets is at most $0.1b$ and the expected mask size is at most $2zn$. Markov's inequality gives a realization with at least $b/2$ targets represented and $m\le8zn$ occupied sites, since the two exceptional probabilities sum to at most $0.45$. No independence across the translated windows is required.

Multiplication by $w\ne0$ preserves binary dissociation. The captured targets thus have at least $2^{b/2}$ distinct subset sums, all expressible on the same $m$ sites by integer coefficient vectors with sum of absolute coefficients at most $tb$. Even when chosen representations for different targets overlap arbitrarily, there are at most $2^m\binom{m+tb}{m}$ such vectors: choose the coordinate signs and use stars and bars for the absolute values. For $v=b/m$ it follows that

```math
           v\ln2/2\le\ln(2e(1+tv)),\qquad v\le C_1\ln(2t).
```

For the last inequality use $\ln(1+tv)\le\ln(1+t)+\ln(1+v)$ and absorb $\ln(1+v)$ for large $v$. Consequently $b\le C_2zn\ln(2t)$. Substituting $z$ and letting $r$ increase to $R_t(y)^{1/t}$ proves (1). One factor $\ln(2t)$ pays for finding a full representation in a random mask. The second bounds the number of integer vectors on the common positions.

## Why spread containment need not match the masked word measures

Even for consecutive powers at the original prime width, near-certain existence of a primitive move in either direction need not give a large matching between fair words and their translates. Let $q=2t+1$ run through the odd primes. For each $q$ choose $r$ sufficiently large relative to $q$ and a prime $2^{rq-1}<p<2^{rq}$ with $p\equiv1\pmod q$. Such primes exist in every sufficiently large dyad for each fixed $q$ by the prime number theorem in arithmetic progressions. Put $n=rq$ and choose $x$ of exact order $q$. The $q$ exponent classes each contain $r$ copies. For $w=\sum_{j=0}^{t-1}x^j$, choosing one copy in each of the first $t$ classes yields $r^t$ all-positive nondegenerate representations. The uniform law on them is $r$-spread, with the signs fixed throughout. [Primes in arithmetic progressions](https://kskedlaya.org/ant/chap-primes-in-ap.html)

Here is the integer control for these assertions. At a primitive complex $`q`$th root $\zeta$, the only rational linear relation between $1,\zeta,\ldots,\zeta^{q-1}$ is their sum. Every nonzero reading with integer coefficients of absolute value at most $2r+2$ has nonzero integer norm at most $[q(2r+2)]^{q-1}<p$ when $r$ is sufficiently large. Thus equal prime readings of such words have coefficient differences proportional to the all-ones vector whenever the difference is within this bound. This includes every comparison between binary words and also the translations by $w$ here. It gives $b=q-1$ exactly, since a dissociated set cannot repeat a class or contain all $q$ classes. In particular $w$ is nonzero and the displayed representations have no zero subsum.

Take mask density $z=C\ln(2t)/r$ with a fixed $C>4$ and fair bits on the retained sites. With probability at least $1-2t(1-z/2)^r=1-o(1)$, each of the first $t$ classes contains both a retained zero and a retained one. This single word then admits a primitive move by $w$ in each direction. Nevertheless its two fair endpoint laws, conditional on the mask, have expected common mass $O(rz/t)=o(1)$.

Indeed, write $N_j$ for the number of ones in class $j$. On both the ordinary and translated outputs the contrast

```math
        V=\sum_{j=0}^{t-1}N_j-\sum_{j=t}^{2t-1}N_j
```

is well defined as a function of the endpoint. Its coefficients annihilate the all-ones ambiguity, including on cross-comparisons. Translating by $w$ shifts the contrast by $t$. Conditional on the mask, its variance is one fourth of the total number of retained sites in those $2t$ classes. Thresholding midway between its two conditional means and using Chebyshev bounds the common mass by at most $`8\mathop{\mathrm{Var}}(V\mid\text{mask})/t^2`$. The claimed estimate follows by averaging. Common endpoint mass is an upper bound for the mass of every fractional pairing of the two word laws, by summing the smaller mass of each endpoint. This rules out a transport conclusion at the spread-containment scale under the spread assumption alone. Here $r\asymp n/b$ and the orders are below the high-order cutoff in Lehmer's question.

The transport scale in this example is $rz$ of order $t$. If $rz/t\to0$ and $rz\ge1$, the averaged common mass is at most $2\exp[-c t/(rz)]+\exp[-c trz]$. Indeed except with probability $\exp[-c trz]$ the first $2t$ classes contain at most $4trz$ retained sites. Conditional on the mask, Hoeffding's inequality for the contrast about its mean gives the displayed test error. In particular at the spread-containment density the common mass is exponentially small in $t/\ln t$.

If instead $rz/t\to\infty$, the averaged common mass tends to one. Conditional on the mask, the counts of ones in its first $t$ classes are independent binomials with respective retained counts $k_j$. The squared Hellinger distance, with convention one minus affinity, between a fair binomial on $k$ trials with mass $a_j$ and its one-step translate is at most $1/(k+1)$. Indeed
```math
  \sum_j (\sqrt{a_j}-\sqrt{a_{j-1}})^2
    \le \sum_j\frac{(a_j-a_{j-1})^2}{a_j+a_{j-1}}
    =2\,\mathbb E\left(1-\frac{2B}{k+1}\right)^2
    =\frac{2}{k+1},\qquad B\sim\mathrm{Bin}(k+1,1/2).
```
Use zero endpoint masses outside $[0,k]$ and omit terms with zero denominator. Affinities multiply, so total variation between the two product laws is at most $\sqrt{2\sum_{j<t}1/(k_j+1)}$. Passing from class counts to the actual endpoint can only decrease this. Since $\mathbb E[1/(k_j+1)]=[1-(1-z)^{r+1}]/[(r+1)z]$, the averaged variation is at most $\sqrt{2t/((r+1)z)}$. One can choose $r/t\to\infty$ to realize both regimes in the same power lists.

The same discrepancy is possible at rank $n-o(n)$ on two consecutive geometric blocks with different ratios. Take a torsion block of $rq=o(n)$ positions as above and append $n-rq$ scaled powers of two. Choose $p$ in the dyad for the full $n$ with $p\equiv1\pmod q$. One can choose the common nonzero scale on the doubling block so that all joint endpoint comparisons, also after translation by $w$, preserve the two separate block comparisons. Indeed a nonzero difference in the doubling block rules out at most one scalar for each possible torsion difference. There are at most $2^{n-rq+1}(2r+3)^q<p-1$ forbidden scalars for large $r$. The remaining comparisons with zero doubling difference already obey the norm test. The contrast and its unsuccessful matching persist, while the doubling block alone has $n-o(n)$ dissociated sites. In this version there is a single change between the two progressions.

## Using independence for wider integer digits

For an integer $D\ge1$, let $b_D$ be the largest number of original sites on which digits from $0$ to $D$ give distinct sums. The same argument in every field yields

```math
 R_t(y)^{1/t}\le C\frac{n}{b_D}\ln(2t)
       \left(1+\frac{\ln(2t)}{\ln(D+1)}\right) .                     \tag{2}
```

The assertion is vacuous when $b_D=0$. Use a $b_D$-site maximizing set in the common-mask argument. The captured targets now give at least $(D+1)^{b_D/2}$ distinct sums, with coefficient sum of absolute values at most $Dtb_D$ on the mask. For $v=b_D/m$ the volume bound reads $v\ln(D+1)/2\le\ln(2e(1+Dtv))$. Splitting the right side into $O(1)+\ln(1+D)+\ln(1+t)+\ln(1+v)$ proves (2) as above. In particular, wherever the $t$-digit rank is a positive fraction of the binary rank, the bound has only one factor $\ln(2t)$.

Over a characteristic-zero field, let $d_n$ be the rational linear rank of the original powers. Then

```math
                         R_t(y)^{1/t}\le C(n/d_n)\ln(2t).             \tag{3}
```

Indeed $m$ mask sites span at most $m$ rationally independent captured targets, and one can start from $d_n$ rationally independent sites. For a degree-$`d`$ algebraic number, $d_n=\min(d,n)$. This conclusion transfers to a prime reduction which preserves the entire binary equality partition at width $n$. Choose a common orientation of all sites that agrees with at least $2^{-t}R_t(y)$ representations by averaging. Every pair in this subfamily differs by a word with coefficients in $`\{-1,0,1\}`$, so their characteristic-zero targets agree by the binary partition hypothesis. This target is nonzero because it reduces to $y$, and no nonempty subsum can vanish natively because it would reduce to a vanishing subsum. Apply (3), absorbing the factor two in its constant. Thus an exact lift whose rational degree is comparable to the window rank removes one logarithm from (1) also at the finite mark.

## Disjoint representations have a uniform exponential bound

Here a signed representation of a nonzero $y$ may have vanishing subsums. If $M$ such representations on at most $t$ sites apiece have pairwise disjoint supports, then

```math
                          M^{1/t}\le C n/b.                            \tag{4}
```

Choose a revealed mask of density $z=8M^{-1/t}$ and take independent fair bits on its retained sites, with omitted sites fixed to zero. When $z>1$ the conclusion is immediate. In a support of size $j$ the event that every site is retained and that the bits have one of the two orientations of its representation has probability $2(z/2)^j$. Conditional on this event the two equiprobable endpoints differ by $y$. These events are independent across the $M$ supports. The number $K$ of active supports has mean at least $2M(z/2)^t=2\cdot4^t$. Given the mask, the active supports, the digits outside them, and the digits of inactive supports, the endpoint is a translate of $y$ times a fair binomial variable on $K$ trials. The total variation distance to translation by $y$ is at most the largest binomial point mass, and it is at most $1/2$ for $K\ge1$. An upper bound of $3/4$ follows after averaging since $\Pr(K=0)\le e^{-\mathbb E K}$. By convexity of total variation, the expected distance, averaged over the revealed mask, between the conditional endpoint law and its translate is at most $3/4$.

Use a background on $2n-1$ sites, with the same mask and fair digits law. For every $i\in B$ the averaged conditional variation distance of its endpoint under translation by $yx^i$ is at most $3/4$, by using the translated packets starting at $i$ and bounding the effect of the independent remaining digits by convolution. Conditional on the mask, adding an independent fair bit times $yx^i$ increases entropy by at most $\ln2$ times the variation distance of the current law to that translate: the shared mass of the two bit-conditioned laws can be sampled independently of the bit. Convolutions with previously added bits only decrease these distances. The masked background has conditional entropy at most $2zn\ln2$ on average, while the independent bits on $y x^i$ alone have entropy $b\ln2$. Their sum with the independent background has at least this entropy, also conditional on the mask. Hence $b\le2zn+(3/4)b$, proving (4). The same result for fractional matching number costs a factor of at most $t$ before taking the $`t`$th root, by taking the union of a maximal matching as a cover. A growing collection of heavily overlapping representations may be much larger than any disjoint collection.

For example, suppose a graph has distinct vertex values in the field and distinct sites on its edges, with the difference of the endpoint values equal to the signed power on the edge. If it contains a subdivision of a complete graph on $q\ge3$ original vertices with each edge replaced by a path of length at most $L$, then

```math
                         q-2\le (C n/b)^{2L}.                          \tag{5}
```

The paths through the $q-2$ other original vertices connecting two fixed vertices are edge disjoint. Telescoping gives signed representations of the same nonzero difference, so (4) applies. No assumption on extra additive equalities between paths is needed. With $b/n$ bounded below, such a subdivision with unbounded $q$ must have $L\gg\ln q$.

## Lists with few changes of ratio

The original powers in (1) and (4) allow arbitrary translations of the exponents, since these multiply every represented target by a common scalar. Even a short modification at the end of a doubling list can destroy (1) with binary rank $n-o(n)$. Let $n=\lceil\log_2p\rceil$. Choose an integer $m\to\infty$ as slowly as desired with $m^3=o(n)$ and put $L=\lfloor n/m^2\rfloor$. Keep $n-(m-1)L$ original powers of two. Append, for each $s=1,\ldots,m-1$, the length-$`L`$ doubling list

```math
                      (4^s-1)2^j,\qquad 0\le j\lt L.
```

All $n$ entries are distinct, also up to sign at sufficiently large primes. They are positive integers below $p/2$, and the odd parts $1,4^1-1,\ldots,4^{m-1}-1$ distinguish the blocks. All but $O(n/m)$ sites retain their genuine original entries, the ratio differs from two at at most $m-1$ joins, and the retained prefix alone has binary log support $(n-o(n))\ln2$ and dissociated rank $n-o(n)$.

For each $0\le a<L-2m$ the added sites include every edge difference between vertices $2^a4^i$, $0\le i<m$. Each Hamiltonian cycle of this complete graph supplies a primitive signed relation of weight $m$. A proper nonempty choice of its directed edges has nonzero vertex imbalance, with coefficients in $`\{-1,0,1\}`$. Its sum cannot vanish over the integers by dominance at the largest power of four, or modulo $p$ by the bound $2^a\sum_{i<m}4^i<p$. Every edge difference determines both endpoints of the edge in the underlying list of integer powers of two, by its odd part and its two-adic valuation. Consequently the support of a Hamiltonian cycle determines all of its vertices and thus the smallest exponent $a$. The cycles give at least $(L-2m)(m-1)!/2$ different positioned primitive relations up to overall sign. Dividing by $n$ and taking the $`(m-1)`$st root gives a quantity of order at least $m$. The supports can alternatively be normalized by their least list position, losing at most $n$ placements per resulting shape. Here a sparse set of modified positions explains all these cycles. On genuine powers (5) even bounds the order of a complete graph whose edge labels use one site each, at positive binary rank fraction.
