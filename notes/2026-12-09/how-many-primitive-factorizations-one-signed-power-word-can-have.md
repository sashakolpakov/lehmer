# How many primitive factorizations one signed power word can have

For a signed zero word $W$ on distinct power sites, let $Z(W)$ be its number of unordered partitions into nonempty zero subsums that are minimal with the prescribed signs. At the empty word put $Z=1$. For a fixed nontorsion algebraic unit $\alpha$ and width $n$, write $A_n(\alpha)$ for the maximum of $Z(W)$, allowing unused sites. The limit

```math
 \Gamma(\alpha)=\lim_{n\to\infty}\frac{\ln A_n(\alpha)}{n}
```

exists and is finite. At either sign of the degree-ten Lehmer number it is strictly positive. At this one source there are also pairs of factorizations whose overlapping parts form connected sets of arbitrarily large size. Both conclusions hold for actual prime power lists at their original logarithmic widths as specified below.

## An upper bound from the primitive returns beginning at one site

Normalize each native primitive signed zero by translating the least exponent to zero and making its coefficient positive. Let $T_s(\alpha)$ count the resulting templates of size $s$. Whenever $0<z\le1$ satisfies $\sum_{s\ge1}T_s(\alpha)z^s\le1$, every fixed signed word on $m$ occupied sites has $Z(W)\le z^{-m}$. For a nonempty word, choose its least occupied site and branch on the unique part containing it. At size $s$ there are at most $T_s(\alpha)$ options: the translate and its overall sign are already fixed. Each leaves a signed return on $m-s$ sites. Induction gives the bound. It uses only templates that fit in the ambient window, so also applies to returns in any prime power list using its own truncated counts.

At a fixed unit, $T_s\le C_\alpha^{s-1}$ for all $s$, with $C_\alpha\le[C d(1+H)(1+H^{-1})]^C$, $d=\deg\alpha$, $H=\ln M(\alpha)>0$ and $C$ absolute. Thus one may take $z=(1+C_\alpha)^{-1}$. On the other hand, concatenating two signed returns on disjoint consecutive windows preserves all factorizations obtained by factoring the two windows separately. Hence $A_{n+m}\ge A_n A_m$. Fekete's lemma and the upper bound prove the claimed finite limit. [Fixed-source exponential template bound](how-many-primitive-signed-sums-a-fixed-algebraic-unit-can-have.md)

Changing $\alpha$ to $-\alpha$ toggles the coefficient signs at the odd exponents. This bijection preserves the entire zero-subsum family of each signed word, hence also its primitive factorizations and all the numbers $A_n$. In particular the matching constructions below also hold at the positive Lehmer number.

The rate is unchanged by full-degree radicals. If $\alpha^b=\beta$ and $[\mathbb Q(\alpha):\mathbb Q(\beta)]=b$, each zero separates into zero subsums on its exponent classes modulo $b$, since $1,\alpha,\ldots,\alpha^{b-1}$ are independent over $\mathbb Q(\beta)$. Each primitive return uses just one class. Therefore $A_n(\alpha)=\prod_{j=0}^{b-1}A_{n_j}(\beta)$, where $n_j$ is that class's length and $A_0=1$. Divide logarithms by $n$ and take the limit at fixed $b$.

## A 31-site full word and its 10,994 factorizations

At the positive root $\lambda$ of $P(T)=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1$, assign positive signs at the following sites and negative signs at all other sites from zero through thirty:

```text
 0, 1, 2, 3, 22, 23, 24, 25, 26, 27, 28.
```

This signed word vanishes. Including the empty and full subsets it has 7,878 zero subwords and 2,404 primitive zero subwords. There are 26 factorizations with two parts, 8,043 with three and 2,925 with four. The total is 10,994. Exactly 100 use parts of size at most eight, 814 use parts of size at most nine, and 1,895 use parts of size at most ten. All 10,994 use parts of size at most twenty. Hence even with that last arity cap the limiting rate is at least $\ln(10994)/31>0.30016$. The result also holds with the odd-indexed signs toggled at $-\lambda$.

Here is an exact way to reproduce the count. Record each signed column in the power basis $1,T,\ldots,T^9$ modulo $P$. If $v$ represents $T^j$, the next unsigned column has entries $v_{i-1}-P_i v_9$ for $0\le i<10$, with $v_{-1}=0$. Split the 31 signed columns into groups of 15 and 16. Enumerate the subset-sum vectors on each side, retaining all their support masks. Match each left vector with its negative on the right to list every zero support; opposite vectors match exactly in the integral power basis. In order of increasing size, retain each nonempty zero support containing none previously retained. These are the 2,404 primitive masks. For a zero support $S$, set $q(\varnothing)=1$ and use the polynomial recursion

```math
       q(S)=x\sum_{A\ni\min S,\ A\subseteq S}q(S\setminus A),
```

summing over retained primitive masks $A$. At the full mask this gives $26x^2+8043x^3+2925x^4$. Restricting the sizes of $A$ gives the three truncated counts above. As a separate encoding check, each column coordinate has summed absolute value at most 88 over the 31 sites, so evaluating vectors as balanced-base $2^{16}$ integers distinguishes every subset sum. In that encoding the complementary-sign flip maps the 7,878 full zero signings bijectively to the zero subwords of the displayed word, by taking the set of flipped sites.

## All matchings of two sets of rows at a single fixed source

Let $\lambda=1.176280818\ldots$ be the degree-ten Lehmer number and take $\alpha=-\lambda$. For every integer $r\ge2$ there is a fixed block length $B_r$ with the following properties. On its entire set of sites there is a signed return and at least $r!$ distinct primitive factorizations of it. On this block, $2r$ disjoint nonempty distinguished rows support the two sides of every permutation matching. Every matched pair of rows is a union of primitive parts. Every primitive part inside it meets both rows.

Indeed at $\alpha$ the target 1 has a positive finite Laurent representation avoiding **any prescribed finite set of sites**. Apply this fact repeatedly to get $2r$ disjoint representations. Within each remove zero subsums as long as possible. What remains still represents 1 and has no nonempty zero subsum. Translate all the rows by the same exponent to put them in a finite interval. Their common value stays nonzero. Give the first $r$ rows positive coefficients and the other $r$ negative coefficients. For every matching between the two classes, each matched pair is a signed return, and any decomposition of that pair into primitive parts has the asserted crossing property. Choose such a decomposition once for each potential pair. The row labels met by the chosen parts determine the matching, so distinct permutations yield distinct factorizations. [Disjoint exact representations at minus Lehmer's number](disjoint-nonzero-binary-representations-at-minus-lehmers-number.md)

To fill the block, give every remaining site of the central interval an arbitrary sign. Change signs on its odd sites to read the resulting central word at $+\lambda$. The prescribed-central-word completion theorem extends it on both sides to an entire signed return once the full interval length is a sufficiently large multiple of the order of $T$ modulo $(T-1)\bar P$ over $\mathbb F_2$, where $P$ is the minimal polynomial of $\lambda$. Choose both added lengths sufficiently large. The parity condition holds because the center is full and the full interval of powers has zero sum modulo $2\mathbb Z[\lambda]$ at that length. Restore the signs on odd sites and translate the full interval to start at zero. The distinguished signed word on the rows and the entire block both vanish at $\alpha$. Their difference is a signed return on the complementary sites. Fix one primitive factorization of this complement for all matchings. [Completion of an arbitrary fixed central pattern](exact-parity-omissions-and-littlewood-multiples-at-a-small-salem-number.md#completing-a-finite-prescribed-central-pattern)

For two factorizations, join occupied sites which belong to a common part of either. If their two row matchings differ by an $r$-cycle, **every connected component meeting a distinguished row meets all $2r$ rows**. A site in a component lies in one part of each matching. Each part meets the row matched to its own row, so the set of rows met by the component is closed under both matchings. The graph of the two matchings on the row labels is one cycle. In particular the component uses at least $2r$ actual sites, and no subset consisting of fewer than $2r$ of the distinguished sites can be a nonempty union of parts for both factorizations. This concerns a pair of factorizations. Other factorizations can interpolate between the two matchings.

Concatenate $\lfloor n/B_r\rfloor$ copies independently. The result covers at least $n-B_r+1$ sites and has at least $(r!)^{\lfloor n/B_r\rfloor}$ factorizations, with each part of size at most $B_r$. Taking $r=2$ proves $\Gamma(\alpha)>0$. At every sufficiently large prime admitting a reduction of $\alpha$, all signed returns and their primitives agree with the native ones throughout $n=\lfloor\log_2p\rfloor$: each nonzero native signed sum has nonzero integer norm at most $n^{10}\lambda^{n-1}<p$. In particular the whole maximum $A_n$ is preserved. A positive proportion of primes in every sufficiently large dyad have a reduction with order greater than $\sqrt p$. The same fixed source thus gives arbitrarily large matching cycles at eligible prime multipliers, while its logarithmic factorization count stays bounded per site. [Fixed-source prime-order count](disjoint-nonzero-binary-representations-at-minus-lehmers-number.md#the-number-of-endpoints-at-one-cardinality)

## The rate a counterexample sequence would require

Along any hypothetical sequence of nontorsion algebraic units with $H=\ln M(\alpha)\to0$,

```math
                \liminf\frac{\Gamma(\alpha)}{\ln(1/H)}\ \ge\ 1.
```

At each fixed unit the embedding box bounds the native binary support by $C_\alpha n^d e^{nH}$. Choose a degree-one reducing prime sufficiently large that $n=\lfloor\log_2 p\rfloor$ gives $h=(\ln K_n)/n\le2H$ and $n^d e^{nH}<p$. Its reduction may be required to have order above $\sqrt p$: the degree-one prime ideal count in a dyad is $(1+o(1))X/\ln X$ at the fixed source, while summing the nonzero norms of $\alpha^j-1$ for $j\le\sqrt{2X}$ removes at most $(H+o(1))X/\ln X$ ideals. Distinct degree-one prime ideals are counted with their individual norm factors. The norm inequality transfers every signed return and every possible signed subreturn at this width to the unit. [Prime-ideal count and norm bound](disjoint-nonzero-binary-representations-at-minus-lehmers-number.md#the-number-of-endpoints-at-one-cardinality)

Apply the short-layer near-full factorization bound at these primes for any fixed $\lambda_0\ge1$. It gives a word whose log count divided by $n$ is at least $(1-1/(2\lambda_0)-o(1))\ln(1/h)$, which by supermultiplicativity bounds $\Gamma(\alpha)$ from below. Divide by $\ln(1/H)$, take the liminf across the sources, then let $\lambda_0$ grow. Thus the coefficient required in this limit is independent of the degree, while the known finite upper bound for $\Gamma$ still depends on the source. [Short-layer counts for the original list](https://github.com/1337isnot1337/solved-conjectures/pull/1332)
