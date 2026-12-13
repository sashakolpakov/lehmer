# One periodic set of free bits in many large binary fibers

For a prime $p$ let $X=\log p$, $m=\lfloor X/(2\log 2)\rfloor$, and let $L_j$ be the least length of an arithmetic progression in $\mathbb F_p$ containing $1,y,\ldots,y^{j-1}$ with nonzero common difference. Write $A=\log(p/L_m)$ and $R=\log(L_{2m}/L_m)/A$. Consider any sequence with
```math
       p\to\infty,\quad A\ge(\log X)^5,\quad
       \mathop{\mathrm{ord}}_p(y)>50(X/A)^2,\quad R\to0.
```
Set $H$ equal to the log Mahler measure of the recovered unit, so that $`H\sim 2\log 2\, R`$. A binary fiber at width $w$ is the set of words on the first $w$ sites with one prescribed endpoint $\sum_i a_i y^i$.

For every fixed integer $t\ge2$ there exists a block width $b\to\infty$ with $b=o(m)$ and **one** set of positions $I\subset[0,b)$ with
```math
                   |I|/b=1-2^{-1/t}+O(\sqrt H).
```
The same $I$ works in every complete block of length $b$ for **every integer width** $m\le w\le2m$. For at least
```math
                       \exp((1-1/t-o(1))wH)                              \tag{1}
```
distinct endpoints at each width, the following three statements hold together.

1. Every assignment to the repeated positions $jb+I$ in the complete blocks is realized by a word in that fiber. Changing the assignment in any collection of these blocks requires changing digits only in those blocks.
2. The fiber contains a Cartesian product of choices in these blocks and the trailing partial block with at least $2^w\exp(-(1+o(1))wH)$ words. Compared to the maximum fiber its logarithmic size differs by $o(wH)$.
3. Write $q=\lfloor w/b\rfloor$. The same fiber contains at least $2^w\exp(-(1+o(1))wH)$ distinct $q$-dimensional cubes of words. Each cube has two possible words in each complete block, differing on at least $(1-3\sqrt H)b$ sites of that block. All $2^q$ combinations have the same endpoint. The trailing digits stay fixed in each individual cube.

The errors are uniform across the widths. Taking $t=2$ allows arbitrary prescriptions on about $`29.3\%`$ of the positions at exponentially many endpoints with at least half of the full logarithmic support rate. Increasing $t$ allows the count in (1) to approach the full rate. These conclusions describe a necessary property of a sequence violating the uniform growth bound. Its existence remains open.

## Large local fibers and a common set of free bits

Let $u$ be the marked nontorsion algebraic unit, of degree $d$, given by the two-interval estimate. Along the sequence $H\to0$ and $d\log(2m)=o(mH)$. Every binary partition at width up to $2m$ transfers exactly from $u$ to $y$. A nonzero native signed difference has absolute norm at most $(2m)^d e^{2mH}<p$. The uniform embedding box and the finite maximum-atom bound give, for $1\le l\le2m$,
```math
      Y_l:=|A_l(y)|\le\exp(lH+O(d\log(2m))),\qquad
      \max_s\Pr(X_l=s)\le\exp(-l(H-O(H^2))),
```
where $X_l$ is the endpoint of fair independent bits and $A_l(y)$ their set of endpoints. The first inequality also holds at $l=0$. [Interval reduction and maximum-atom estimate](reading-the-slow-subset-sum-rate-from-two-circular-intervals.md#recovering-the-leading-rate)

Choose $b=o(m)$ so that $d\log(2m)=o(bH)$, for example $b=\lceil\sqrt{m d\log(2m)/H}\rceil$. The local support has at most $\exp((1+o(1))bH)$ elements. The total mass of those with probability below $\exp(-(1+\delta)bH)$ is $o(1)$ for some $\delta\to0$: choose $\delta bH$ to dominate both $d\log(2m)$ and $1$. The largest atom bound then gives at least $\exp((1-o(1))bH)$ local endpoints $e$, each with a fiber $F_e$ of cardinality at least $2^b\exp(-(1+\delta)bH)$.

For a family $F$ of binary words on $b$ sites, let $\mathcal D(F)$ consist of the sets of sites on which every binary prescription occurs among its words. This is a downset and $|\mathcal D(F)|\ge |F|$. For the cardinality, split the family into the two sections on its last site. Any shattered set of the union of sections is shattered without that site. Any shattered set of their intersection remains shattered upon adding it. Induction and inclusion-exclusion give the inequality.

Select a random mask $I$ by including each position independently with probability $\rho=1-2^{-1/t}$. The union of $t$ independent copies is a fair mask. If the union belongs to a downset then every copy belongs, so for every good local endpoint
```math
                 \Pr(I\in\mathcal D(F_e))\ge\exp(-(1+\delta)bH/t).
```
The probability that $||I|-\rho b|>2b\sqrt H$ is at most $2e^{-8bH}$ by the binomial tail bound. Discarding this event and summing over good endpoints gives a single mask of the specified size shattered by at least $\exp((1-1/t-o(1))bH)$ good fibers. Fix it and retain their local endpoints.

## Distinct endpoint strings over the same local alphabet

Identify each retained endpoint with its value in $\mathbb Z[u]$. Greedily thin the alphabet to a set $E$ so that every nonzero difference between its members has modulus greater than $2m$ at some embedding. At most $(Cm)^d$ points are removed per selected endpoint for an absolute constant $C$. Indeed the possible differences bounded by $2m$ everywhere can be packed into coordinate boxes of side $1/4$, as a nonzero integral difference cannot have all its conjugates of modulus less than one. Thus
```math
                       |E|\ge\exp((1-1/t-o(1))bH).
```

Write $w=qb+r$, $0\le r<b$. Choose a most frequent width-$`r`$ endpoint for the trailing block, using the empty word at $r=0$. The $q$ complete blocks may choose arbitrary $e_0,\ldots,e_{q-1}\in E$. These $|E|^q$ strings give distinct endpoints. If two choices coincide, their full width-$`w`$ binary representatives have equal native evaluations. Take the last differing symbol. At any expanding conjugate, divide the difference of preceding digits by the power of $u$ starting this block. This bounds the modulus of the local symbol difference by $2m$. At any contracting or neutral conjugate the difference is already at most $b$ by its definition. This contradicts the thinning. As $qb=w-o(w)$ uniformly, this proves (1). [Carry separation on consecutive blocks](large-binary-blocks-at-every-corner-of-an-affine-cube.md#a-proper-digit-progression-with-the-same-alphabet-in-every-position)

For each symbol string, any local word in $F_{e_i}$ may be chosen independently. The last block has at least $2^r/Y_r$ choices. The product size is therefore at least
```math
         2^w\exp(-(1+\delta)qbH-rH-O(d\log(2m)))
                    =2^w\exp(-(1+o(1))wH).
```
The finite maximum-atom estimate bounds every global fiber by $2^w\exp(-(1-o(1))wH)$. Each $F_{e_i}$ realizes every restriction on $I$, so the product proves the local replacement assertion. This statement concerns the exhibited product inside each fiber; the corrections for one block can be chosen independently of all other prescribed digits.

## Counting cubes whose individual switches change almost an entire block

Write $\bar F$ for the bitwise complements of the words in $F$. For any family $F$ in the uniform binary cube on $b$ sites,
```math
    \Pr(W\in F,\ \mathop{\mathrm{dist}}(W,\bar F)>a)
                          \le \exp(-a^2/(2b)).
```
In fact the bad set and its own complement image have equal mass and Hamming distance greater than $a$. The bounded-differences inequality for distance to the bad set bounds that common mass by the displayed quantity. [Two separated cube sets](../../solved-conjectures/research/lehmer-mahler-measure/how-a-binary-collision-decomposes-into-short-returns.md#covering-almost-every-nonzero-site-of-the-collision)

Apply this with $a=3b\sqrt H$. For every retained $F_e$, its density is at least $\exp(-(1+\delta)bH)$, so a proportion $1-o(1)$ of its words have a partner in the same fiber differing on at least $(1-3\sqrt H)b$ bits. Thus at least $|F_e|/3$ distinct unordered pairs per complete block are available for all sufficiently large primes. Choosing one such pair on every complete block and one fixed word in the trailing fiber specifies a cube. Each of the at least $2^r/Y_r$ choices of trailing word is counted, and stays fixed only inside its own cube. Distinct choices give distinct cubes as sets of binary words, by projection on each block. The preceding product count now loses at most a factor $3^q$, whose logarithm is $o(wH)$ since $bH\to\infty$. This proves the last assertion.

## Consecutive intervals on which every pattern occurs

For a binary family $`F\subset\{0,1\}^w`$ of density $e^{-hw}$ let $J$ be the number of starting positions where some length-$`\ell`$ pattern is missing from its projection, $1\le\ell\le w$. Let $T_\ell(n)$ count binary words of length $n$ having no run of $\ell$ zeros. The exact finite upper bound on fiber size is
```math
      \frac{|F|}{2^w}\le\frac{T_\ell(J+\ell-1)}{2^{J+\ell-1}},
              \qquad hw\ge J\log(2/\lambda_\ell),                       \tag{2}
```
where $\lambda_1=1$ and for $\ell\ge2$ the number $\lambda_\ell\in(1,2)$ solves $\sum_{j=1}^\ell\lambda_\ell^{-j}=1$. The first bound is attained by forbidding $\ell$ zeros at one consecutive cluster of $J$ starting positions, leaving all other bits unrestricted. Every other window accepts every pattern: set its outside bits to one, so its overlap with each prohibited window has length less than $\ell$.

To prove optimality, choose one missing pattern at each of the $J$ starts. At a single bit position, change that bit to zero in each prescribed pattern covering it. The union of the prohibited cylinders can only shrink in cardinality. Indeed fix all the other bits. If an unrestricted cylinder matches, both bit values were and remain prohibited. Otherwise the matching cylinders fixing that bit now forbid at most one value, and none arise unless some value was already prohibited. Repeat over all bits. Thus it suffices to consider all-zero forbidden patterns with the specified starts.

Use a doubly infinite fair bit process and let $Z$ record the current trailing run of zeros, truncated at $\ell$. Only the given $w$ bits enter the forbidden-window events. The initial stationary tails $p_j=\Pr(Z\ge j)$ obey $p_j=2^{-j}$ for $0\le j\le\ell$. Conditional on avoiding all active windows examined so far, the tails always satisfy
```math
                        p_j\le p_{j-1}/2\qquad(1\le j\le\ell).
```
A free new bit replaces $p_j$ by $p_{j-1}/2$, with the zeroth tail kept at one. At an active ending position, avoiding the prohibited word then conditions on $Z<\ell$, replacing $p_j$ by $(p_j-p_\ell)/(1-p_\ell)$, including $j=0$. Both operations preserve the tail inequalities. In particular a free bit always increases $Z$ in stochastic order from any such conditional law. The transition is monotone by coupling the new bits. Future survival on any prescribed schedule is a nonincreasing function of the current $Z$.

Now insert a gap of free bits between two consecutive active checks on any schedule. The law just after the earlier check meets the tail inequalities. The gap increases $Z$ in stochastic order before the remaining schedule, and hence can only decrease the survival probability. Removing all gaps maximizes survival, giving exactly the first expression in (2) for a consecutive cluster.

For $n<\ell$ one has $T_\ell(n)=2^n$, and for $n\ge\ell$ the terminal zero run gives $T_\ell(n)=\sum_{j=1}^\ell T_\ell(n-j)$. It follows by induction that $T_\ell(n)\le 2^{\ell-1}\lambda_\ell^{n-\ell+1}$ for all $n$. This proves the second inequality in (2). The recurrence also bounds $T_\ell(n)/\lambda_\ell^n$ between the positive minimum and maximum of its initial values, since each subsequent ratio is a convex combination of earlier ones. Thus $\log(2/\lambda_\ell)$ is the optimal constant multiplying $J$ uniformly in $w$. As $\ell\to\infty$ it is asymptotic to $2^{-\ell-1}$: the roots increase and are at least the golden ratio for $\ell\ge2$, while $2-\lambda_\ell=\lambda_\ell^{-\ell}$ implies $\ell(2-\lambda_\ell)\to0$.

For any algebraic unit of degree $d$, the same inequality gives a finite certificate for its log Mahler measure. If one maximum width-$`w`$ fiber omits patterns at $J$ starts, then
```math
                \log M(u)\ge \frac Jw\log(2/\lambda_\ell)
                                 -O(d\log(2w)/w).
```
Indeed the largest fiber has density at least the reciprocal of the total support, and the embedding box bounds that support by $(Cw)^d e^{w\log M(u)}$. This applies at a single source and width regardless of whether the slow-prime hypotheses hold.

In each of the product fibers in (1), all but $O(2^\ell H+\ell/b+b/w)$ of the fraction of starting positions accept every $\ell$-bit prescription with changes confined to their own block. Indeed apply (2) inside each complete local fiber and discard windows crossing a boundary or meeting the trailing block. Thus almost every sliding window has this complete freedom whenever $2^\ell H\to0$ and $\ell=o(b)$. In particular the permissible consecutive length grows to within an arbitrarily slowly diverging additive term of $\log_2(1/H)$.

## Simultaneously prescribing entire disjoint intervals

One can choose the common free mask to consist of consecutive tiles of $\ell$ bits. Assume $\ell\to\infty$ with $\ell 2^\ell H\to0$. Choose $b$ as before, rounded up to a multiple of $\ell$, and write $a=b/\ell$, $M=2^\ell$. There is a common collection of whole tiles of relative size
```math
                  (1+o(1))\big(1-(1-2^{-\ell})^{1/t}\big).              \tag{3}
```
Arbitrary patterns can be prescribed on all bits in all selected tiles simultaneously, at every exhibited fiber and in all its complete blocks. The endpoint count (1), the product-size estimate, and the switch-cube estimate remain valid for this choice. For example one can take $\ell=\lfloor\log_2(1/H)-2\log_2\log_2(1/H)\rfloor$.

View each local fiber as a family $F\subset[M]^a$, and write $\mathcal D_M(F)$ for the coordinate sets on which every $M$-ary pattern is attained. The multivalued shattering inequality gives
```math
                  |F|\le \sum_{I\in\mathcal D_M(F)}(M-1)^{a-|I|}.
```
For an elementary induction take the union $U$ and intersection $V$ of the $M$ sections on the last coordinate. Then $|F|\le(M-1)|U|+|V|$. A shattered set of $U$ is shattered without the last coordinate and a shattered set of $V$ remains shattered after adding it. This proves the weighted inequality. Consequently the probability of tile shattering under a Bernoulli-$`1/M`$ mask is at least $|F|/M^a$. Taking the union of $t$ independent masks of bias $\rho=1-(1-1/M)^{1/t}$ gives exactly that law. The shattering probability for one such mask on each good fiber is at least $e^{-(1+\delta)bH/t}$ as before.

Here $a\rho/(bH)\to\infty$. The binomial multiplicative tail inequality permits discarding masks outside $(1\pm o(1))a\rho$ tiles with probability $o(e^{-2bH})$, by choosing a relative error tending to zero sufficiently slowly. The preceding averaging, thinning and product arguments now give (3) and the claimed simultaneous freedom.

## Every large window of every maximum fiber

A uniform word in any **maximum** fiber loses the same information per bit in every sufficiently long interval. The statement covers sets of intervals and all Rényi orders. In the slow regime above let $F$ be any maximum width-$`w`$ fiber, $m\le w\le2m$, and choose $W$ uniformly from $F$. Let $T$ be a union of $a\ge1$ intervals of total length $L$. Simultaneously for every such fiber and set with $L/((a+1)d\log(2m)/H)\to\infty$,
```math
         \mathop{\mathrm{Ent}}_\alpha(W_T)
                      =L\log2-(1+o(1))LH\qquad(0\le\alpha\le\infty).   \tag{4}
```
In particular the result measures both the number of patterns present and the largest probability of any single pattern in the window. At this scale almost every binary pattern is absent in every window of every maximum fiber. At the smaller scale $2^\ell H\to0$, almost every window of every maximum fiber admits all patterns by (2) and its overall density.

Here is a native statement at all degrees and widths. For an algebraic unit $u$ of degree $d$ let $B_j$ be the maximum cardinality of a width-$`j`$ binary fiber, with $B_0=1$. Use $F,W,T$ as above in characteristic zero. Then
```math
       \mathop{\mathrm{Ent}}_\alpha(W_T)
          =\sum_{I\text{ component of }T}\log B_{|I|}
                              +O((a+1)d\log(2w)),                        \tag{5}
```
with an absolute implied constant independent of $\alpha$. This holds for all $0\le\alpha\le\infty$ and uses no bound on the measure of $u$.

Fix a reference word $`W^*`$ in any width-$`w`$ fiber. For another word $W$ in it define $`c_i=u^{-i}\sum_{h<i}(W_h-W_h^*)u^h`$ at each cut. Its other expression $`c_i=-\sum_{h\ge i}(W_h-W_h^*)u^{h-i}`$ shows that it is an algebraic integer. At expanding conjugates use the prefix formula and at the others the suffix formula. Thus $|\sigma c_i|\le w$ at every embedding. By the integral norm packing above, each cut has at most $K=(Cw)^d$ carry values for an absolute $C$. The local endpoint difference on $[i,j)$ is $u^{j-i}c_j-c_i$, in coordinates starting at that interval. Consequently the patterns visible on $T$ in any one fiber number at most $K^{2a}\prod_{I\subset T}B_{|I|}$, taking the product over components: fix the two carries of each component and use the maximum local fiber sizes.

For each specified pattern on $T$ the number of completions is at most $K^{2(a+1)}\prod_{I\subset T^c}B_{|I|}$ by applying this support estimate to the complementary components. Concatenating local maximizing words in all components of $T$ and its complement, with their endpoints fixed separately, yields $B_w\ge\prod_{I\subset T,T^c}B_{|I|}$. Divide the completion bound by $B_w=|F|$. The negative logarithm of the largest individual probability is now at least $\sum_{I\subset T}\log B_{|I|}-2(a+1)\log K$, while the support bound gives the opposite bound on the order-zero entropy. Every Rényi entropy lies between these extremes, proving (5). For a fiber of cardinality at least $B_w/e^v$ only the lower side loses an additional $v$.

There is also a single limiting rate in (5). Supermultiplicativity of $B_n$ gives $g=\lim_{n\to\infty}\log B_n/n=\sup_n\log B_n/n$. A cut into two equal parts gives $B_{2n}\le (2Cn)^d B_n^2$ by specifying the one middle carry. Iterating on dyadic multiples of $n$ and summing $\sum_{j\ge0}2^{-j}(1+j+\log(2n))$ gives
```math
                 ng-O(d\log(2n))\le\log B_n\le ng .
```
Hence (5) equals $Lg+O((a+1)d\log(2w))$ for every algebraic unit. For the finite prime problem exact transfer through width $2m$ applies. The support lower bound $B_l\ge 2^l/Y_l$ and the finite maximum-atom bound sandwich the sum in (5) between $L(\log 2-H)-O(a d\log(2m))$ and $L(\log 2-H+O(H^2))$. This proves (4).

At any single cut and in any fiber, the Shannon mutual information between the left and right words is exactly the entropy of the carry. Each side determines that carry by its corresponding formula, and conditional on the carry the two sides are independent uniform choices in their prescribed local fibers. In particular the mutual information is at most $d\log(Cw)$ even for a fiber much smaller than the maximum.
