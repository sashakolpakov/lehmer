# Long gaps and dispersed moves in the binary matching test

In the [finite matching test](a-binary-matching-test-at-every-small-modulus.md#the-test), every edge may be required to change exponentially many sites in a power of the mask parameter. Moreover the sites of **each** move must be dispersed on every small stride, even if one chooses the starts and lengths of the progressions after seeing the move.

## Statement

As there, the prime has $n$ bits, $x$ has order at least $n$, $B=\lfloor n/16\rfloor$, the $N=4B+1$ sites are $`[-2B,2B+1]\setminus\{0\}`$, $Q\ge2048$ is even and the mask size is $\lfloor N/Q\rfloor$. A move is the signed difference of the two words along an edge with $+1$ at zero adjoined. It has weight $k$ including the marked term. We keep the primitive, odd-site and local independence requirements from that test and also the [joint probability requirements](the-size-of-a-component-in-the-primitive-matching-test.md#graphs-and-the-stronger-local-check).

For the additional tests take $d$ to be the least degree through $\lfloor n^{1/3}\rfloor$ of a monic integer polynomial with constant coefficient $\pm1$ and coefficient maximum at most $2^{2\lfloor n^{1/3}\rfloor}$ vanishing at $x$ modulo $p$. Restrict to inputs where this integer exists.

**Theorem.** Uniform exponential growth is equivalent to the same mean matching upper bound below $1/2$ with the following further restrictions on the graph. For each move require

~~~math
      k\ge 2^{Q^{1/4}},\qquad
      \text{some two successive occupied sites have distance }
                         \ge d Q^{5/4}.                               \tag{1}
~~~

For each integer $1\le r\le 2^{k^{1/4}}$, take **any** list of $s\le\sqrt{k}$ finite arithmetic progressions of step $r$ in $\mathbb Z$, of total length at most $d/16$. Length counts sites. If the list covers all $k-1$ changed positions, assign each such position to any one covering progression. With $p_i$ the fraction assigned to progression $i$, require

~~~math
               \boxed{\displaystyle -\sum_{i=1}^s p_i\ln p_i
                                            \ge \ln(Q/64).}            \tag{2}
~~~

Use zero for the term at probability zero. In particular **fewer than $Q/64$ progressions of total length at most $d/16$ cannot cover the changed sites** for large $Q$. Indeed $\sqrt k>Q$ eventually by (1). The modulus tests and these progression tests all apply to the same graph, at both endpoints. Under failure of growth we again obtain mean matching fraction at least $0.9$ for arbitrarily large $Q$.

The search over progressions in (2) is finite. Unused progressions can be discarded, and the ends of each used progression can be trimmed to assigned sites. The entropy comparison can also be made by integer products by multiplying by $k-1$ and exponentiating.

## Preserving the matching in separated intervals

We need only construct the examples under failure. Use the same [strict degree record trials](disjoint-translates-of-the-whole-binary-set-at-a-fixed-integer-weight.md#proof-of-the-fixed-stride-criterion) with lift $\beta$, actual degree $d$ as detected by the finite test, and $H=\ln M(\beta)\to0$. All positive powers preserve degree, and $R=n^{-1}\ln|A_n|$ satisfies $H/R\to1$, $R\gg(\ln n)^{-3}$, where $A_n$ is the ordinary binary sumset. All binary partitions on intervals of length at most $n$ are preserved. We have $d\le n^{1/3}$.

Put $w=2R$. Retention probabilities on even and odd sites will be $u=\epsilon w$ and $v=K w$, with $\epsilon>0$ sufficiently small and then $K$ sufficiently large, fixed throughout. Let $Q$ be the largest even integer at most $1/(4K w)$, so $QH\to1/(8K)$.

Start with sites $0,\ldots,2B-1$. Keep successive blocks of length

~~~math
                   L=\lceil dH^{-9/7}\rceil
~~~

separated by $g=\lfloor\eta L\rfloor$ omitted sites, truncating at the end. Here $\eta>0$ is a sufficiently small fixed number depending on $\epsilon,K$. In particular $L=o(B)$. In the blocks sample independently with probabilities $u,v$ as above. Write $G(u,v)$ for the expected entropy of the binary sum given the mask.

The [entropy bounds (6) for consecutive rows](one-marked-bit-and-any-second-residue-class.md#entropy-estimates-on-translated-intervals), before omitting sites, imply

~~~math
 \begin{aligned}
      G(u,v)&\le 2BH+O(d\ln n),
      \\ G(0,v)&\ge 2BH(1-Ce^{-cK})-O(\eta Bv)-o(BH).
 \end{aligned}
~~~

Indeed deleting an odd site costs at most $v\ln2$, and only $O(\eta B)+o(B)$ sites were omitted.

There are at least $B/2$ available even sites. The sum of the mutual informations about their individual bits when forced present is $\partial_u G(u,v)$, bounded by $(G(u,v)-G(0,v))/u$ by concavity. Consequently at one available even site, when forced present, the information is at most

~~~math
                  C'\frac{e^{-cK}+\eta K+o(1)}{\epsilon}.
~~~

Translate this site to zero. The other available sites lie in the prescribed test interval. Choose $K$ large and then $\eta$ small so the expected overlap with the unit translate on the nonmarked sites exceeds $0.99$ eventually, by the [binary variance inequalities](one-marked-bit-and-any-second-residue-class.md#the-information-in-the-marked-bit). The [primitive coupling](many-independent-primitive-returns-in-the-same-residue-pattern.md#matching-before-deletions) realizes this overlap by a matching. The portion using only even sites is at most the expected overlap on the full even row with retention $u$, by fixing odd bits and enlarging the available list. This is $O(\epsilon)$ by (5) of the marked bit estimate. Fix $\epsilon$ small enough that this portion is below $0.01$.

## Every surviving move crosses a gap

Remove also the moves confined to the block containing zero. Their contribution is bounded by the expected overlap on $[-L,L]$ with the marked site excluded and retention $v$. This is $o(1)$ by the [short interval argument](a-binary-matching-test-at-every-small-modulus.md#deleting-all-short-moves-at-once). Indeed the [fourth root bound](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md) gives log support per position on $[-2L,2L]$ at least a constant times

~~~math
          H^{27/28}\ln(1/H)^{3/4}.
~~~

This divided by $H\ln(1/H)$ tends to infinity, so the dissociated size $b$ satisfies $b/(LH)\to\infty$ by the shattering bound. The resulting overlap bound is $O(Lv/b)=o(1)$.

Every move remaining in these matchings has a gap of at least $g$. All gaps $`G_*`$ of a primitive move satisfy $`G_*H\le d\ln k`$ by the nonzero integer norm across the cut, as in the same short interval argument. Thus

~~~math
      g\gg d H^{-9/7},\qquad
      \ln k\ge gH/d\gg H^{-2/7},\qquad
      |e|\le k d\ln k/H                                             \tag{3}
~~~

for every occupied exponent $e$, since zero is occupied. This proves (1) eventually. It also restricts the range of possible starts in (2).

## Counting all the moving progressions

We bound the number of moves violating (2). First fix $k,r,s$ and consider a covering list witnessing failure. Discard unused progressions and denote their lengths by $l_i$, taking $s$ to be the number left. Then $s\le d/16$. Replace each progression by at most two larger grid intervals along its residue class modulo $r$ as follows.

Use coordinates $j$ on each class $a+rj$ with $0\le a<r$. For the $`i`$th progression let $h_i$ be the least power of two at least $\max(l_i,d/(16s))$. Take the intervals of length $h_i$ starting at multiples of $h_i$ which meet its assigned sites. Since $l_i\le h_i$, at most two intervals are needed. Use separate labels even when the intervals coincide. Their total length is at most

~~~math
        2\sum_i h_i\le 4\sum_i(l_i+d/(16s))\le d/2.
~~~

Splitting each original color into at most two increases the entropy of the assigned labels by at most $\ln2$. The new entropy is therefore less than $\ln(Q/32)$.

There are $O(\ln(2s))$ possible dyadic lengths for each grid interval. For each length, over all $r$ residues the number of possible intervals is at most

~~~math
                      C(r+sk\ln k/H)
~~~

by (3) and $h_i\ge d/(16s)$. This removes the degree from the count of starts. There are at most $(k+1)^{2s}$ choices of the color counts. Thus **over all** the allowed $r,s$ the number of ordered lists of cells with counts is

~~~math
                   \exp\big(O(k^{3/4}+\sqrt k\ln k)\big)=e^{o(k)}.
~~~

Indeed $\ln r\le k^{1/4}\ln2$, $s\le\sqrt k$, and $1/H=O(Q)=O(k^5)$ by the retained weight cutoff.

For each list give the marked term a separate singleton color. Apply [the tree bound (3)](a-tree-bound-for-primitive-returns-on-several-progressions.md#a-consequence-for-random-subsets) with $\gamma=\beta^r$ and coefficients given by the powers at the starts. The degree is $d$ by power stability and the sum of the widths is below $d$. Thus each such list and count vector gives at most

~~~math
                         (8Q/32)^{k-1}
~~~

possible moves. Overcounting label assignments only increases this estimate.

Under the independent mask a single directed move can account for an expected fraction at most $(1/(8Q))^{k-1}$ of a matching, by retention at most $1/(4Q)$ and the prescribed starting bits. Thus removing all moves violating (2) costs at most $e^{o(k)}32^{1-k}$ per weight. This is summable with $o(1)$ total loss since the weight cutoff grows.

## Imposing the vertex conditions

Take the graph on the full words allowing moves satisfying the primitive and odd-site conditions and (1)–(2). The matchings constructed above show that its expected matching fraction exceeds $0.97$ eventually, since one can copy them on every assignment outside the mask. Enlarging to independent retention $1/(4Q)$ on every site only increases the matching fraction.

Apply [simultaneous deletion at both endpoints](a-binary-matching-test-at-every-small-modulus.md#simultaneous-deletion-at-both-endpoints) together with [pruning by matching probability](the-size-of-a-component-in-the-primitive-matching-test.md#pruning-by-matching-probability). Their proofs bound the total lost even when the two types of deletions alternate, since each group at a vertex can be removed only once. The loss is $o(1)$. The local tests concern surviving edges, so the restrictions already imposed on individual moves persist. As in the original test the uniform mask of size $\lfloor N/Q\rfloor$ gives expected fraction at least $0.9$.

In particular even a family of highly dispersed moves must support the large components in the joint test. We have not excluded this possibility.
