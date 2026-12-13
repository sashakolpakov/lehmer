# Synchronizing primitive moves in several genuine power directions

Between any two nonempty binary endpoint fibers there is a coupling of their uniform laws supported on primitive differences. A signed difference is primitive here when no nonempty subset of its differing sites already sums to zero. For a tree of endpoints these pairwise couplings extend to every edge at once by sampling children conditionally on their parents. Cycles of power increments give a different result. [Two-fiber primitive coupling](primitive-switches-preserve-the-binary-fiber-marginals.md#transport-between-two-endpoint-fibers)

Write $`\phi=(1+\sqrt5)/2`$. For every odd prime $`r`$ there are $`8^r`$ explicitly specified fibers of binary words at $`x=\phi^{1/r}`$ with the following property at every width $`n\ge 8r`$. Prescribe edges between the fibers using only increments by single powers of $`x`$. Among all joint choices of one word from each fiber, each word individually uniform there, the largest probability of every prescribed difference being primitive is **exactly $`(89/90)^r`$**. The same holds at the original logarithmic width in arbitrarily large retained prime graphs at each fixed $`r`$. Every one of these units has Mahler measure $`\phi`$.

There is always a simultaneous primitive section if the uniform marginal requirement is dropped, even if all pairs of endpoints are prescribed. Minimize one generic linear cost on the binary cube separately in each fiber. A nonempty signed zero subsum in the difference of two minimizing words could be flipped in both, changing the costs in opposite, nonzero directions. Any prescribed primitive pair can be included in such a section. First put a dominant penalty on departure from their common bits. On their disagreement set no other word with the common bits and either given endpoint exists, by primitivity. A generic sufficiently small perturbation finishes the selection.

## Four power increments and eight fibers

At the ordinary golden ratio take the eight corners

```math
 y_i=\phi^4+i_0\phi^2+i_1\phi^5+i_2\phi^6,\qquad i=i_0+2i_1+4i_2,\qquad i_j\in\{0,1\}.
```

Require all twelve edges of the cube, together with the move from $`y_3`$ to $`y_4`$. The latter increases the endpoint by $`\phi^6-\phi^5-\phi^2=\phi^3`$. Thus all thirteen moves are by actual powers. Write a binary word with low-to-high digits $`b_j`$ as the integer $`\sum_j 2^jb_j`$. In the table a word marked with an asterisk is charged $`1/3`$. All other words have zero charge.

| Corner | Coordinates in $`1,\phi`$ | Binary words |
| --- | --- | --- |
| 0 | 2, 3 | 11, 12, 16* |
| 1 | 3, 4 | 15*, 19, 20 |
| 2 | 5, 8 | 43*, 44*, 48, 64* |
| 3 | 6, 9 | 47, 51*, 52*, 67, 68 |
| 4 | 7, 11 | 59, 60, 75*, 76*, 80 |
| 5 | 8, 12 | 63*, 79, 83*, 84* |
| 6 | 10, 16 | 107, 108, 112, 139, 140, 144 |
| 7 | 11, 17 | 111, 115, 116, 143, 147, 148 |

All eight fibers stabilize at width eight since the largest endpoint $`11+17\phi`$ is less than $`\phi^8=13+21\phi`$ and every weight is positive. To check the entries, start with $`(1,0)`$ for the first power and apply $`(a,b)\mapsto(b,a+b)`$ at each step. Sum the vectors selected by the bits.

Exactly 48 tuples satisfy the thirteen requirements, and each has exactly three marked words. This is a short finite check. Extend a tuple in corner order, trying each listed word and keeping it if every already prescribed difference is primitive. The successive tuple counts including the empty tuple are $`1,3,6,12,18,20,24,48,48`$. To test the difference from a word $`b`$ to a word $`c`$, enumerate the nonempty submasks $`s`$ of their exclusive-or and reject if flipping $`s`$ preserves the endpoint of $`b`$. The accompanying verifier implements precisely this test and checks the number of marked words in every surviving tuple. [Exact finite verifier](verify_simultaneous_primitive_power_moves.py)

On success the total charge is one. Under any uniform-marginal law the expected total charge is

```math
 \frac13\left(\frac13+\frac13+\frac34+\frac25+\frac25+\frac34\right)
          =\frac{89}{90}.
```

This proves the upper bound. For equality the verifier exhibits a subprobability of mass $`178/180`$ on the 48 successful tuples. For each corner and word it checks by integer arithmetic that the assigned mass does not exceed the uniform marginal. The leftover marginal measures have identical mass and can be coupled after normalization. This gives a law of the claimed success probability. There is an exact distinction among the directions. The twelve cube edges and all twelve face diagonals together admit a simultaneous primitive coupling of mass one, witnessed in the same file by integer weights of total 60 on 56 tuples. The additional body diagonal used for the upper bound is itself a single power.

## Exact multiplication across the residue classes of exponents

Over $`K=\mathbb Q(\phi)`$, the polynomial $`T^r-\phi`$ is irreducible for every odd prime $`r`$. A proper monic factor of degree $`l`$ would give, by multiplying its roots, an element of $`K`$ whose $`r`$th power is $`\phi^l`$. Bézout's identity would make $`\phi`$ an $`r`$th power in $`K`$. Its real positive root $`u`$ would be an algebraic integer and a unit of norm $`-1`$, with $`1<u<\phi`$. The trace $`u-u^{-1}`$ would be an integer strictly between zero and one. This proves independence of $`1,x,\ldots,x^{r-1}`$ over $`K`$. The conjugates of $`x`$ are the $`r`$th roots of the two conjugates of $`\phi`$, so $`M(x)=\phi`$.

For every $`I=(i_0,\ldots,i_{r-1})\in\{0,\ldots,7\}^r`$ use the endpoint $`\sum_{t<r}x^ty_{i_t}`$. Independence over $`K`$ makes these endpoints distinct. Its fiber consists exactly of the independent choices from the table in the $`r`$ residue classes of exponents. All the classes have at least eight available sites. Vary one corner coordinate along one of the thirteen local edges while fixing the others. Every such edge is a shift by $`x^{t+rj}`$ for $`j\in\{2,3,5,6\}`$.

In a successful tuple, an edge varying coordinate $`t`$ must keep the bits of every other residue class unchanged. Indeed the endpoint of each such class stays fixed, so a nonzero difference there is by itself a signed zero subsum. Since each local corner graph is connected, the bits selected in class $`t`$ must consequently depend only on $`i_t`$. Thus a successful global tuple factors into $`r`$ successful local tuples.

Let $`c(i,b)`$ be the charge from the table. For a global tuple of chosen words $`B(I)`$ put

```math
 Z=\sum_I\prod_{t=0}^{r-1}c(i_t,B(I)_t).
```

On success $`Z`$ factors into the product of the local charge sums and equals one. It is always nonnegative. Each endpoint marginal is the uniform product on its residue classes, hence $`\mathbb E Z=(89/90)^r`$ for **any** joint coupling. Conversely use $`r`$ independent optimal local laws to construct a word at each global corner. This has the prescribed marginals and succeeds with probability $`(89/90)^r`$. The argument also proves exact multiplicativity for any finite family of primitive-move constraints that splits in independent residue classes, by multiplying an optimal nonnegative fractional cover of the successful local tuples.

At the specific native width $`8r`$ this obstruction also occurs around an ordinary random endpoint. In each residue class an independent uniform byte belongs to one of the eight fibers with probability $`36/256`$. Almost surely along a sequence of independent bytes, a fraction $`36/256+o(1)`$ of the first $`r`$ classes have this property. Vary those corner coordinates and fix all others at the sampled endpoints. If there are $`s`$ such classes, the same proof gives optimal success $`(89/90)^s`$. The word distributions on the fixed classes may be sampled once and used for every proposed endpoint.

## An obstruction at Lehmer's Salem number

Write $`\beta`$ for Lehmer's degree-ten Salem number. At every width at least 23, there is a collection of native fibers for which the probability of simultaneously primitive differences on all pairs is at most $`659/660`$. Here the differences include sums of powers. The four-direction assertion above uses a smaller set of constraints.

Assign a coordinate $`o_s\in\{-1,1\}`$ to each primitive zero support $`s`$, with the two signs encoding its opposite orientations as binary subwords. For a chosen word $`b`$ let $`D_b`$ consist of the inclusion-minimal nonzero masks whose flip keeps its endpoint fixed. For $`s\in D_b`$ use $`\epsilon_{b,s}=1`$ if the integer mask of the bits of $`b`$ on $`s`$ is smaller than its complement there, and $`-1`$ otherwise. If all pairwise differences are primitive, no two selected words specify different orientations at the same $`s`$. Complete all unspecified orientations arbitrarily. Then the word $`b`$ is selected in its fiber exactly when $`o_s=\epsilon_{b,s}`$ for all $`s\in D_b`$. Indeed every other word in that fiber reverses $`b`$ on some single block in $`D_b`$.

Use the fibers of the following words, and their bitwise complements at the chosen width. The signs in this list give integer weights $`c_b`$.

```math
\begin{aligned}
 c_b=1  &\quad(b=7752,6152,7179,3552,2504,3784),
 \\ c_b=-1 &\quad(b=7176,7681,3808,6155,480,3528,3720,65586).
\end{aligned}
```

Symmetrize an arbitrary uniform-marginal joint law by applying whole-word complementation to every selected word and swapping the complementary fiber labels with probability one half. The success probability is preserved. Extend the assigned orientations on success and use any orientations on failure, choosing the law equivariantly under complementation so that every odd sign moment vanishes. Write $`\delta`$ for failure probability, $`f_b`$ for the size of the fiber, and $`d_b=|D_b|`$. The probability of the prescribed sign cylinder differs from $`1/f_b`$ by at most $`\delta`$. Expanding its indicator therefore gives

```math
 \left|\frac{2^{d_b}}{f_b}-1-
 \sum_{\substack{\varnothing\ne S\subset D_b\\ |S|\ {\rm even}}}
     \mathbb E\!\prod_{s\in S}o_s\prod_{s\in S}\epsilon_{b,s}\right|
        \le 2^{d_b}\delta .
```

In the linear combination with the displayed weights, every sign-moment coefficient cancels exactly. The weighted constant side is $`2/15`$ and $`\sum_b |c_b|2^{d_b}=88`$. Hence $`\delta\ge1/660`$. To verify all three integers/rationals, the checker represents powers in the basis $`1,\beta,\dots,\beta^9`$ and enumerates the width-23 fibers by splitting the sites after position eleven. Every listed positive endpoint lies below $`\beta^{23}`$, checked using the rational bracket $`1.176<\beta<1.177`$, so the masks and fiber counts persist at all larger widths. Complementation supplies the other half of the constraints even as their endpoints vary. [Exact even-moment verification](verify_simultaneous_primitive_power_moves.py)

For all sufficiently large prime $`r`$, the same product argument gives success at most $`(659/660)^r`$ on reciprocal units $`\beta^{1/r}`$ of Mahler measure $`\beta`$. Indeed $`T^r-\beta`$ is irreducible over $`\mathbb Q(\beta)`$ for these primes: otherwise the factor-product and Bézout argument would put infinitely many distinct positive roots $`\beta^{1/r}`$ in this fixed field. Their degrees and conjugate absolute values are bounded, so only finitely many such algebraic integers exist by the coefficient bounds. For the product upper bound, use finite linear programming duality. The maximum mass of a subprobability on successful local tuples with marginals dominated by uniform is the minimum total uniform cost of nonnegative weights on the local words whose sum is at least one on each successful tuple. Every dominated subprobability extends to the required uniform marginals by coupling the equal leftover masses. Multiplying optimal local dual weights therefore proves the asserted bound, as in the golden-ratio calculation. At each fixed $`r`$ the prime transfer below applies with degree $`10r`$ and Mahler measure $`\beta<2`$. These radical extensions are reciprocal; the base case itself is Salem.

## Reduction at the original prime width

Fix $`r`$, and at a reducing root modulo an odd prime $`p`$ take $`n=\lceil\log_2p\rceil`$. Every ternary polynomial of degree below $`n`$ at $`x`$ has zero native value or absolute norm at most $`n^{2r}\phi^{n-1}<p`$ for all sufficiently large $`p`$, by taking the product of the bounds at its conjugates. Hence the entire binary partition and the signed zero-subsums agree at those roots. The finitely many fixed corner endpoints and edge differences are represented by the displayed native words and powers, so the complete optimization transfers. There are arbitrarily large such primes, for example from prime divisors of integer values of the monic minimal polynomial with unit constant term. Evaluating at multiples of a putative finite list of its prime divisors gives unbounded values coprime to that list.

The signed jumps remain distinct by the same norm bound. A walk of at most $`n^3`$ jumps to $`1/2`$ would give $`2W(x)-1`$ divisible by the reducing prime, where $`W`$ has degree below $`n`$ and coefficient absolute sum at most $`n^3`$. This algebraic integer is nonzero because $`1/2`$ is not integral, and its absolute norm is at most $`(2n^3+1)^{2r}\phi^{n-1}<p`$ eventually. This verifies both graph retention conditions. The fixed-$`r`$ prime limit is taken before allowing $`r`$ to grow. [Definition of the retained graphs](a-distance-and-two-laplacians-on-the-prime-cycle-for-the-full-mahler-gap.md)

This rules out uniformly positive success for such simultaneous primitive couplings on retained geometric lists of varying degree. The obstruction is compatible with exponential binary growth since its native Mahler measure is fixed above one. A positive uniform rate over all eligible lists remains unproved.
