# How many erased digits disconnect the binary relation graph?

Let $`A_m(x)`$ be the binary subset sums of $`1,x,\ldots,x^{m-1}`$ for a nonzero element $`x`$ of a field. On a subset of these positions, join two sites if a signed zero sum uses both and no proper nonempty subsum with the same signs vanishes. After erasing sites we build this graph again using only the surviving digits. The components describe the finest partition of the digits whose separate subset sums combine independently. [Relation graph and factorization](connected-binary-relations-in-a-prime-cycle.md#the-partition-determined-by-the-binary-words)

There is a finite bound valid in every characteristic. Suppose the relation graph on $`m\ge2`$ consecutive sites is connected and, for an integer $`t\ge0`$,
```math
                   |A_m(x)|<2^{\lceil m/(t+1)\rceil}.                 \tag{1}
```
For every $`N\ge(t+1)m`$, the relation graph on $`0,\ldots,N-1`$ stays connected after **any** $`t`$ or fewer sites are erased. At a fixed nontorsion algebraic unit there is also an exact eventual answer for the minimum number of erasures. When the graph is connected at all sufficiently large widths, the minimum stabilizes and can always be realized by isolating one endpoint.

## A signed return avoiding prescribed positions

Call a minimal signed zero sum *rooted* if its least occupied exponent is $`0`$. Suppose $`D`$ is a set of at most $`t`$ positive offsets that meets the support of every rooted return of width at most $`m`$. From $`0,\ldots,m-1`$ greedily take the smallest remaining exponent $`i`$ and remove $`i`$ and the remaining sites $`i+D`$. The resulting list has at least $`\lceil m/(t+1)\rceil`$ sites and no two differ by an element of $`D`$. If two binary words on the list had the same sum, their signed difference would contain a minimal zero subsum. Translating its least exponent to zero gives a rooted return avoiding $`D`$. Consequently all binary sums on the list are distinct, contradicting (1).

It follows that at any surviving site with an $`m`$-site window available to the right there is a surviving rooted return joining that site to a strictly larger one at distance at most $`m-1`$. For the left direction apply the argument to $`x^{-1}`$, since reversing the powers gives $`|A_m(x^{-1})|=|A_m(x)|`$. After at most $`t`$ erasures there is an intact block of $`m`$ consecutive sites, since otherwise the $`t+1`$ gaps have room for only $`(t+1)(m-1)`$ survivors. Its internal relation graph is a translate of the connected graph at width $`m`$. From anywhere to the left, take strictly increasing moves until reaching this block. Each move has length less than the block, so it cannot jump over it. The reflected argument joins every site on the right. This proves the finite assertion.

For example, put $`N=\lceil C\log p\rceil`$ and let $`k=o(N)`$, $`k\ge2`$. At **every prime**, if the graph at width $`k`$ is connected and $`|A_N(x)|\le p^\delta`$ with
```math
                     \delta < \frac{C\log 2}{(t+1)^2},
```
then the full graph survives every $`t`$ erasures for large $`p`$. Use $`m=\lfloor N/(t+1)\rfloor`$. Its overlapping $`k`$-site windows give connectivity, and $`|A_m|\le|A_N|`$ gives (1). This applies to the split and nonsplit groups, and simultaneously to each power satisfying the same two hypotheses.

## Exact eventual minimum for a fixed unit

For a source $`y`$, write $`\tau^+(y)`$ for the minimum size of a set of positive offsets meeting every rooted return at $`y`$ over all widths. Assign the value $`+\infty`$ if no finite set does this. For a nontorsion algebraic unit $`\alpha`$ whose relation graph is eventually connected put
```math
         \tau=\min\{\tau^+(\alpha),\tau^+(\alpha^{-1})\},\qquad
         h=\lim_{m\to\infty}m^{-1}\log |A_m(\alpha)|.
```
The smallest number of sites whose erasure leaves at least two vertices and a disconnected recomputed graph is **exactly $`\tau`$**, at every sufficiently large width.

First, $`\tau`$ is positive and finite. Some conjugate of $`\alpha`$ has modulus $`r<1`$ by the unit norm and Kronecker's theorem. Choose $`L`$ with $`r^L/(1-r)\le1`$. No finite signed sum on the exponents $`L,L+1,\ldots`$ can cancel a digit of modulus one at zero, by the strictly smaller finite geometric sum. Thus $`\{1,\ldots,L-1\}`$ meets every rooted return. A transversal attaining $`\tau`$ isolates zero, or the last site by reversal, at every sufficiently large width.

For the lower bound fix $`t=\tau-1`$. Each direction admits a finite family of rooted returns that no $`t`$ offsets can meet simultaneously. To see this, choose a rooted return. A transversal must choose one of its positive offsets. At each such choice, choose a new return avoiding all the offsets picked so far, and branch again over its positive offsets. Continue through depth $`t`$, including a return avoiding each final $`t`$-element choice. There are finitely many nodes, and no $`t`$ offsets meet all the chosen returns. Take $`m`$ large enough to contain these families in both directions and to have a connected full graph at width $`m`$. The intact-block argument above applies with these families in place of (1). It proves that no $`t`$ deletions disconnect any width $`N\ge(t+1)m`$.

The greedy construction applied to an optimal transversal at all widths gives
```math
          \frac{\log2}{h}-1\le\tau\le L-1 .
```
For the lower bound in the reflected direction use $`h(\alpha^{-1})=h(\alpha)`$. In particular, for a Salem unit with $`H=\log\alpha`$ and eventually connected graphs, one can use $`r=e^{-H}`$ and $`h\le H`$. The lower and upper bounds as $`H\to0`$ are respectively $`(\log2)/H-1`$ and $`(\log(1/H)+O(1))/H`$. For the golden ratio the translates of $`1+X-X^2`$ are minimal and connect every width $`N\ge3`$, while erasing site $`1`$ isolates zero since $`r^2/(1-r)=1`$ at the contracting conjugate. Its eventual minimum is exactly one. [Native support-growth upper bound](why-exact-subset-sum-minimizers-mix-exponent-classes.md#how-often-a-minimizer-can-descend-to-a-smaller-measure)

## Consequence for runs of small supports

Fix $`t`$ and a run length $`J`$. If Lehmer fails, the equal-order configurations from the prime-cycle criterion can be required to retain connected graphs at the prescribed prefix $`k(p)\to\infty`$ after **every** $`t`$ erasures. In that construction choose a power-reduced unit of measure so small that the support rate of each of its first $`J`$ powers is below $`\log2/(t+1)`$, while their spacing gcds are all one. For any prescribed finite list of doublings take $`J`$ at least the largest exponent in that list. In each native graph choose $`m`$ where (1) and connectivity both hold. Once $`k(p)\ge(t+1)m`$ the finite result applies. All signed equalities at this prefix transfer to the marked reductions simultaneously by the fixed-source norm estimate. The order condition and the small full-support bounds are the ones in the original prime-cycle criterion. [Equal-order construction](connected-binary-relations-in-a-prime-cycle.md#one-string-of-powers-at-a-single-exact-order)

Thus ruling out a fixed run with a fixed erasure budget on a density-one set of primes still suffices for the Mahler gap. At budgets tending to infinity the endpoint construction eventually disconnects every fixed native source, including the sources used for the fixed-run converse. A bound for runs at a fixed budget remains open.
