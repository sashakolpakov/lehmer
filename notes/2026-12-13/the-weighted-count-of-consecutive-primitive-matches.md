# The weighted count of consecutive primitive matches

Let $`\nu(y)=h_y/N`$ count the fair binary words on the positive exponents through $`n-1`$, where $`N=2^{n-1}`$. At an odd prime use $`n=\lceil\log_2p\rceil`$, so at least one cycle site has zero mass. At a nontorsion algebraic unit use its additive power lattice. Define the consecutive overlaps and their first moment by

```math
 b_l=\sum_y\min_{0\le j\le l}\nu(y+j),\qquad A=\sum_{l\ge1}l\,b_l.
```

The sum is finite for every word list. Every $`b_l`$ has an exact simultaneous interpretation in the primitive graph, and $`A`$ recovers the first-order small Mahler measure in every signature. Writing $`H=\ln M(\alpha)`$, one has

```math
 A\le \frac{1}{2(e^{2H}-1)},\qquad
 \limsup_{n\to\infty}\left|A-\frac{1}{2(e^{2H}-1)}\right|\le C
                 \quad (0\lt H\lt H_0)
```

for absolute constants $`C,H_0>0`$. The left inequality holds at every native width. In particular the weighted count has leading term $`1/(4H)`$ with an absolute additive error after the width limit. This gives an equivalent finite-group question: is $`A`$ bounded at all sufficiently large primes on the retained power graphs defined by the distance-to-$`1/2`$ criterion? The same criterion lifts all adjacent binary comparisons at its original width. Each occupied run therefore lifts consistently by iterating its adjacent comparisons, and distinct native endpoints in any fiber cannot coincide modulo $`p`$. Conversely every fixed source with $`M<\sqrt2`$ has retained reducing primes arbitrarily far out with the same labeled partition. These two directions prove the equivalence once the estimates above are established. [Distance criterion and adjacent comparisons](primitive-switches-preserve-the-binary-fiber-marginals.md#an-exact-path-cover-on-the-tail-cube)

## Simultaneously maximizing the number of segments of each length

Permit a common finite replication of all tail vertices, with primitive edges between copies when their originals are joined. Divide each count by the replication factor. In any path cover the number of segments of $`l`$ edges starting at a prescribed endpoint $`y`$ is at most $`\min_{0\le j\le l}h_{y+j}`$ after this division. Every point along the segment consumes a separate vertex of its fiber.

These bounds can be attained simultaneously at **all** endpoints and lengths. At each positive integer height $`h`$ take all consecutive runs of $`\{y:h_y\ge h\}`$ as endpoint paths. Each endpoint lies in exactly $`h_y`$ of them. For each endpoint path choose a random lift starting uniformly in its first fiber and following the primitive uniform-marginal couplings at consecutive pairs. Each occurrence of an endpoint then uses each of its words with probability $`1/h_y`$. Across all paths, the expected total usage of each word is exactly one. All choices have rational probabilities. Clearing denominators and assigning a distinct copy to each occurrence gives an actual replicated cover attaining every segment bound. This argument requires uniform couplings along a path; it imposes no simultaneous coupling around cycles. [Primitive coupling proof](primitive-switches-preserve-the-binary-fiber-marginals.md#transport-between-two-endpoint-fibers)

For a path with $`t`$ vertices, $`t^3=t+6\sum_{l=1}^{t-1}l(t-l)`$. Consequently the maximum mean squared length of the path containing a uniform vertex, over replicated covers, is $`1+6A`$. The triangular edge-weight argument on any such cover gives a primitive ensemble of mean row of squared norm at most $`1/(2A)`$ when $`A>0`$. The cube-coordinate variance is unchanged by uniform replication. At a native source the mean polynomial bound is $`e^{2H}-1`$ from below. This proves the first inequality. [Triangular weights and the mean polynomial](primitive-switches-preserve-the-binary-fiber-marginals.md#what-the-lengths-of-the-paths-force)

For a **single specified interval** one can attain its segment bound without replication. Send flow of value $`m=\min_{0\le j\le l}h_{y+j}`$ along it by the successive primitive couplings, distributing $`m/h_{y+j}\le1`$ units at each word in layer $`j`$. Splitting each vertex into an entrance and an exit of capacity one gives a finite network with integral capacities. An integral maximum flow therefore gives $`m`$ disjoint primitive paths traversing the full interval. The replication above ensures simultaneous attainment on overlapping intervals.

## Controlling all interval minima with a one-step residual

Here is a discrete estimate used for the reverse bound. On a line of mesh $`s\le1`$, write $`v_i=s(i-t)`$ and let $`g_i`$ be the normalized masses proportional to $`e^{-v_i^2/2}`$. For masses $`\nu_i`$ of total $`w`$ put $`\nu_i=w g_i a_i`$, omitting a zero-mass line. Define

```math
 e_i=w\,\frac{2g_{i-1}g_i}{g_{i-1}+g_i}(a_{i-1}-a_i),\qquad
 A(\nu)=\sum_{i\lt j}(j-i)\min_{i\le k\le j}\nu_k .
```

Uniformly in the mesh origin,

```math
 |A(\nu)-w A(g)|\le C s^{-3}\sum_i(1+|v_i|)^3|e_i|,\qquad
 A(g)=2/s^2+O(1).
```

For the first assertion take a site $`o`$ closest to zero. On each interval the difference from $`w a_o\min(g_i,g_j)`$ is bounded in absolute value by $`w\min(g_i,g_j)`$ times the sum of $`|\Delta a|`$ along the interval spanned by $`i,j,o`$. The lower comparison uses the minimum of $`a`$ there and unimodality of $`g`$. For the upper comparison use the endpoint with smaller $`g`$. For an edge $`u>o`$ the sum of the factors $`(j-i)\min(g_i,g_j)`$ involving it is at most

```math
 C s^{-3} g_u(1+|v_u|)^2 .
```

Indeed $`j\ge u`$. For fixed $`j`$, the indices $`i<j`$ with $`|v_i|\le v_j`$ contribute at most $`Cs^{-2}(1+v_j)^2g_j`$. Farther to the left bound $`g_i/g_j`$ by $`\exp[-(|v_i|-v_j)^2/2]`$ and sum the shifted Gaussian mesh to obtain the same bound. Summing over $`j\ge u`$ uses $`g_{u+k}/g_u\le e^{-(ks)^2/2}`$. Here $`g_u=\min(g_{u-1},g_u)`$; reflect for a left edge, paying at most a constant for mesh indexing. Finally $`\sum g_i a_i=1`$ bounds $`w|a_o-1|`$ by $`Cs^{-1}\sum|e_i|`$ by telescoping to each $`i`$ and summing outward Gaussian tails. These estimates yield the stated error.

For $`A(g)`$, decompose $`g`$ into its superlevel intervals by integrating in the height. This represents a sample from $`g`$ by first choosing an interval with weight equal to its length in sites times its height differential, then a uniform position on it. All interval midpoints have coordinate of magnitude at most $`s/2`$. Within an interval of $`t`$ sites the coordinate variance is $`s^2(t^2-1)/12`$. The segment identity gives $`\mathbb E(t^2-1)=6A(g)`$. The full Gaussian mesh variance is $`1+O(s^2)`$ uniformly in the mesh origin: midpoint quadrature has error at most $`Cs^2\int|f''|`$ for each of the three Gaussian functions giving normalization and the first two moments. Total variance now gives $`A(g)=2/s^2+O(1)`$.

## Applying the estimate on each native integer line

Put $`b=\sqrt{1-e^{-2H}}`$. Use the stable real linear functional on the signed endpoint from the first-bit estimate. It takes value $`b^2`$ at one, and its scalar on the full signed sum is $`L_n`$. Its second moment tends to $`b^2`$, its variance at each width is at most $`b^2`$, and it is a fair sign sum. The true first-sign posterior mean $`m`$ satisfies $`\limsup_n\|m-L_n\|_2=O(b^3)`$ uniformly as $`H\downarrow0`$. [Stable functional and posterior theorem](../../solved-conjectures/research/lehmer-mahler-measure/reading-the-first-bit-of-a-geometric-subset-sum.md#the-first-sign-and-its-linear-predictor)

On every coset of $`\mathbb Z`$ give a binary tail endpoint $`y`$ the coordinate $`v(y)`$ obtained by applying that functional to $`2y-\sum_{j=1}^{n-1}\alpha^j`$ and dividing by $`b`$. Its mesh is $`s=2b`$. At a common full binary endpoint $`y`$ the value of $`L_n`$ is $`b(v(y)-b)`$, and its probability is $`(\nu(y-1)+\nu(y))/2`$. Its posterior sign is $`m=(\nu(y-1)-\nu(y))/(\nu(y-1)+\nu(y))`$. For the reference Gaussian the corresponding normalized difference is precisely $`\tanh L_n`$. Hence the residual on that edge is

```math
 e_y=(\nu(y-1)+\nu(y))(m-\tanh L_n).
```

The sum across all lines of $`(1+|v(y)|)^3|e_y|`$ has limit superior $`O(b^3)`$. Indeed $`v(y)=L_n/b+b`$ under the full word law, so its fixed moments are bounded by the sign-sum moment bounds. Cauchy–Schwarz handles $`m-L_n`$, and $`|L_n-\tanh L_n|\le C|L_n|^3`$ handles the rest. Summing the line estimate at $`s=2b`$ therefore costs only $`O(1)`$ in $`A`$. Since the line weights sum to one,

```math
 A=\frac{1}{2b^2}+O(1)=\frac1{2(e^{2H}-1)}+O(1)
```

in the asserted limit-superior sense. The finite sum of common consecutive overlaps, including all intermediate residues on every segment, is thus enough to recover the divergent statistic. A uniform upper bound on that sum for the retained prime graphs remains open.

The same argument identifies the length distribution in that simultaneous cover. In the limit of sufficiently large widths followed by $`H\downarrow0`$, for every fixed $`u>0`$ one has

```math
 b_{\lfloor u/s\rfloor}\longrightarrow 2\Phi(-u/2),\qquad
 \Pr_{\rm paths}\{s\,\ell\ge u\}\longrightarrow e^{-u^2/8},
 \qquad s=2\sqrt{1-e^{-2H}} .
```

The second probability samples paths uniformly in the replicated superlevel cover. To verify the first limit, the Gaussian line calculation above also gives $`\sum|\nu-wg|=O(b^2)`$ across the lines in limit superior: telescope from $`o`$, bound each outward tail by $`C/s`$ times the Gaussian edge weight, and use the center estimate. The gradient of $`\nu-wg`$ has total absolute mass $`o(b)`$. Indeed its residual contributes $`O(b^3)`$; the remaining part is $`\tanh L_n`$ times the sum of the two neighboring mass errors. On $`|v|\le R`$ this costs $`O_R(b^3)`$. Outside the band it costs $`b\,o_{R\to\infty}(1)`$ by the uniform Gaussian and sign-sum tail bounds. Sliding a minimum over $`l+1`$ entries changes its value under a perturbation by at most the absolute initial error plus the total variation of the perturbation on that interval. Summing costs $`O(b^2)+l\,o(b)=o(1)`$ at $`l=\lfloor u/s\rfloor`$. The reference slide is the minimum of its endpoint Gaussians by unimodality. Its sum tends uniformly over the mesh origin to the common area $`2\Phi(-u/2)`$ of two standard Gaussians separated by $`u`$, where $`\Phi`$ is the standard normal distribution function.

For the second limit, the rescaled piecewise-linear interpolants of $`b_l`$ are convex, being sums of positive parts of path lengths minus $`l`$. At $`u>0`$ their one-sided slopes converge to the derivative of the smooth limiting function, by bounding them by the difference quotients on both sides. Also $`1-b_1=2\sqrt{H/\pi}+O(H^{3/2})`$ in the iterated limit by the first-bit accuracy estimate. Since $`(b_{l-1}-b_l)/(1-b_1)`$ is the fraction of paths with at least $`l`$ vertices, the derivative yields the claimed survival probability. This describes paths attaining all the segment counts simultaneously.
