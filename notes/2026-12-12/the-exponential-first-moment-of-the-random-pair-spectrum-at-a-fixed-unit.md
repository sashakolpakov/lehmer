# The exponential first moment of the random-pair spectrum at a fixed unit

Let $`\beta`$ be a fixed nontorsion algebraic unit and let $`n=2m`$. Uniformly match the positions of $`1,\beta,\ldots,\beta^{n-1}`$. Choose one position from each pair, independently with bias $`q`$, using any fixed orientation of each pair. Two words sampled independently with the same matching give an averaged collision probability $`C_n`$. Put $`t=2q(1-q)`$, $`0<t\le1/2`$, $`\rho=(1-t)/t`$, and $`Y_n=(1-t)^{-m}C_n`$. This is the normalized first spectral moment at the prime reductions. Its baseline one comes from identical choices on every pair.

For the original, unmatched powers, form the one-variable polynomial

```math
 Z_l(s)=\sum_{d\in\{-1,0,1\}^l:\,\sum d_j\beta^j=0}s^{\#\{j:d_j\ne0\}},
 \qquad \Lambda(s)=\lim_{l\to\infty}l^{-1}\log Z_l(s).
```

Then the escape rate is

```math
 \lim_{n\to\infty,\;2\mid n}\frac{\log Y_n}{n}
 =\max_{0\le s\le 1/(2\sqrt\rho)}
       \left\{\Lambda(s)-\tfrac12\log(1+4\rho s^2)\right\}.                  \tag{1}
```

For each $`l`$, replacing $`\Lambda(s)`$ by $`l^{-1}\log Z_l(s)`$ gives a lower bound on this rate and a certified upper bound by adding $`[r\log(1+4l)+O_\beta(1)]/l`$, where $`r`$ is the number of neutral conjugates, including both members of each nonreal pair. This reduces the trace at indefinitely growing widths and arbitrary pairings to finite counts of original signed returns, with two-sided accuracy. At every sufficiently large degree-one prime reduction and the natural even width, $`M(\beta)<2`$ implies exact equality of the ordinary binary partitions. Thus (1) gives the actual prime spectral rate along all such reductions. [The growing annuli and the first moment](the-eigenvalue-distribution-for-one-choice-from-each-random-pair.md)

## The exact positive integral

Write $`R_{j,j}`$ for the number of ordinary returning signed words with exactly $`j`$ positive and $`j`$ negative sites, and $`Z_n^0(s)=\sum_j R_{j,j}s^{2j}`$. The number of pairs on which the two sampled orientations differ has binomial law $`\mathop{\mathrm{Bin}}(m,t)`$. Given $`j`$ such pairs, the positive and negative positions of the difference word form uniformly chosen disjoint $`j`$-sets: on each differing pair the two possible difference signs have equal probability, independently of the chosen bias. Thus

```math
 Y_n=\sum_{j=0}^m \frac{\binom mj\,\rho^{-j}}{\binom{2m}{j,j,2m-2j}}R_{j,j}
 =(m+\tfrac12)\int_0^1 (1-z)^{m-1/2}
        Z_n^0\!\left(\tfrac12\sqrt{\frac{z}{\rho(1-z)}}\right)\,dz.          \tag{2}
```

Indeed the coefficient before $`\rho^{-j}`$ equals $`4^{-j}j!\,\Gamma(m-j+1/2)/\Gamma(m+1/2)`$ by the factorial duplication formula. The beta integral of $`z^j(1-z)^{m-j-1/2}`$ gives precisely this coefficient after the displayed prefactors. Formula (2) also defines a positive expression for every $`\rho>0`$. At $`\rho=1/2`$ it counts the expected **number of signed zero relations** on the $`m`$ matched differences, including the zero relation. Each prescribed matched signed word with $`j`$ nonzero edges has normalized sampling weight $`(2\rho)^{-j}`$; at this parameter every such weight is one.

Concatenating returns gives $`Z_{l+k}(s)\ge Z_l(s) Z_k(s)`$, so its log rate exists and is the supremum of the finite ratios. The extra balance has the same rate. Group the returning $`l`$-blocks by the sum of their signed digits, from $`-l`$ to $`l`$. Match two blocks from each class and negate the second. Cauchy–Schwarz gives $`Z_{2l}^0(s)\ge Z_l(s)^2/(2l+1)`$. On each compact interval of positive $`s`$, log ratios per site converge uniformly for the full returns and the balanced even widths: as functions of $`\log s`$ they are equi-Lipschitz with constant one.

In (2), put $`s=\tfrac12\sqrt{z/(\rho(1-z))}`$. Then $`(1-z)^m=(1+4\rho s^2)^{-n/2}`$, and the residual measure $`(m+1/2)(1-z)^{-1/2}dz`$ has total mass $`2m+1`$. The upper bound in (1), initially with a supremum over all $`s\ge0`$, follows from $`Z_n^0(s)\le Z_n(s)\le\exp(n\Lambda(s))`$ even at unbounded $`s`$. The lower bound follows by restricting to any fixed compact interval about a positive $`s`$, then shrinking that interval. The endpoint $`s=0`$ gives the baseline. This also proves the unrestricted-supremum formula at $`\rho<1`$ whenever that extension is used.

For $`\rho\ge1`$, write $`w=2s`$ and $`w'=1/(\rho w)`$. At $`w\ge1/\sqrt\rho`$ the elementary inequality

```math
 |1+w u|\le\sqrt\rho\,w+u/\sqrt\rho\qquad(-1\le u\le1)
```

holds by checking the two endpoints, and the right side is nonnegative. Dividing by $`\sqrt{1+\rho w^2}`$ bounds it by the normalized factor at $`w'`$, namely $`(1+w'u)/\sqrt{1+\rho w'^2}`$. The coefficient integral for $`Z_n(s)`$ on the dual of the additive power order has factors $`1+w\cos\theta_j`$. Apply the pointwise inequality, then take limits, to restrict the supremum to the range in (1). The simple bound $`1\le Z_l(s)\le(1+2s)^l`$ gives continuity at zero.

## Two-sided certification from a single width

On $`0\le s\le1/2`$ all the Fourier factors $`1+2s\cos\theta_j`$ are nonnegative. The weighted number of signed representations of any prescribed value at width $`l`$ is therefore at most the zero coefficient $`Z_l(s)`$. At a join with last block of length $`l`$, all possible upper block values in a zero representation have all their contracting coordinates bounded by $`1/(1-|\sigma\beta|)`$, all their expanding coordinates by $`1/(|\sigma\beta|-1)`$ using the lower prefix divided by its ending power, and the remaining coordinates by $`l`$. A fixed box with coordinate diameter below one contains at most one point of the order by the integral norm. Covering these ranges gives $`T_l\le C_\beta(1+4l)^r`$ possible carries. For example a product of factors $`(2+4/|1-|\sigma\beta||)`$ over nonneutral embeddings, with an additional factor $`2^{[\mathbb Q(\beta):\mathbb Q]}`$, is a valid constant by taking real intervals and real and imaginary parts of complex coordinates. Thus $`Z_{kl}(s)\le T_l^{k-1} Z_l(s)^k`$ by repeatedly separating the upper block, bounding the lower target by its zero coefficient at each join. This proves the promised uniform finite-width error. For finite-prime transfer every nonzero ordinary binary difference has norm at most $`n^d M(\beta)^{n-1}<p`$ eventually when $`M(\beta)<2`$, with $`d`$ fixed and $`n=2\lfloor(\log_2 p)/2\rfloor`$.

## When the normalized first moment actually tends to one

Define $`Q_\beta=\sup_{0<s\le1/2}(\exp(2\Lambda(s))-1)/(4s^2)`$. This is finite. Indeed nontorsion and the unit condition exclude one- and two-term returns among distinct sites. There are at most $`n B_\beta^j`$ positioned primitive signed relations of size $`j`$. Use the comparable-pair encoding of a labeled relation at an expanding conjugate, whose bound is $`n j! C_\beta^j`$, sum over the prescribed signs and divide by $`j!`$ for distinct labeled positions. Partition each return into a collection of such primitives. Bounding by the product of $`1+s^j`$ over all possible primitives yields $`Z_n(s)\le\exp(O_\beta(n s^3))`$ for all sufficiently small $`s`$. Thus the ratio defining $`Q_\beta`$ tends to zero at zero. [The arity bound and its binary-tree proof](../2026-12-11/counting-primitive-signed-power-relations-by-arity-at-an-expanding-conjugate.md)

At a physical bias with $`\rho<Q_\beta`$, (1) gives strictly positive escape rate. Indeed a point with positive normalized pressure folds to the retained interval if needed. If $`\rho>Q_\beta`$, the normalized first moment instead satisfies $`Y_n=1+O_\beta(n^{-1/2})`$ with constants also depending on the fixed bias. On each compact interval away from zero the strict inequality and folding give an exponential gap in (2). The tail as $`s\to\infty`$ also has a gap, including when $`\rho=1`$. Choose a fixed integer stride $`a`$ whose power at an expanding conjugate has modulus at least three. All ternary words on these stride sites have different values by leading-term dominance. For normalized ternary weights $`(s,1,s)/(1+2s)`$, conditioning on the other sites gives $`Z_n(s)/(1+2s)^n\le[\max(1,s)/(1+2s)]^{\lfloor n/a\rfloor}`$. At infinity this supplies an additional factor strictly below one in the exponential base.

Near zero, the baseline is the integral against the probability measure $`(m+1/2)(1-z)^{m-1/2}dz`$, and $`s=O_\rho(\sqrt z)`$. The small-activity bound gives $`0\le Z_n^0(s)-1\le C n z^{3/2}\exp(Cn z^{3/2})`$ there. Shrink the fixed neighborhood so the exponential is absorbed by half the decay of $`(1-z)^m`$. Integration gives $`O(n^{-1/2})`$. At $`\rho=Q_\beta`$ the variational formula still determines the log rate, and this strict-subcritical argument leaves the ordinary limit undecided. For explicit algebraic examples of both full random-matching injectivity and exponential escape, see the computation below. [Tribonacci and the golden ratio](when-a-random-pairing-is-dissociated-at-the-tribonacci-unit.md)

## The exact polynomial rate in the subcritical region

There is a finite invariant of the ordinary signed returns determining the first correction. A *shape* is a primitive signed return normalized to start at zero. Count its two signs separately. For a shape $A$ of arity $j_A$ write $d_A$ for its signed digit sum and give it cost $j_A/2-1$. All costs are positive. If there is any shape, define

```math
 D=\min_{\substack{(m_A)\ne0,\ m_A\ge0\\\sum_A m_A d_A=0}}
       \sum_A m_A(j_A/2-1).
```

Multiplicities are integers of finite support. The total arity $J=\sum_A m_Aj_A$ is even for a balanced multiset, so $D$ is a positive integer. A shape of arity $j$ paired with its negative gives $D\le j-2$. At cost at most $D$, each shape has arity at most $2D+2$, there are at most $2D$ shapes counted with multiplicity, and the total arity is at most $6D$. The comparable-pair tree enumerates a finite list of shapes at each such arity.

Suppose the normalized pressure in (2) has a uniform strict gap outside every neighborhood of zero, including its tail at infinity. This holds in the strict subcritical physical regime above. It may also hold at the unweighted relation parameter $\rho=1/2$. Then

```math
 Y_n-1\sim n^{-D}
 \sum_{\substack{\text{balanced multisets}\\\text{of cost }D}}
    \frac{(J/2)!}{(2\rho)^{J/2}\prod_A m_A!}.
```

If there are no shapes, $Y_n$ is one at every width. In particular $O(n^{-1})$ always holds in this strict regime. The constant and power require no enumeration of arbitrary matchings.

To prove this, decompose a signed returning word into disjoint translated primitive shapes. Its digits are balanced precisely when their imbalances sum to zero. For a fixed multiset of cost $D$ and $k$ shapes, there are $n^k/\prod_A m_A!+O_\beta(n^{k-1})$ placements with the shapes mutually farther apart than every diameter of a primitive shape of arity at most $6D$. End restrictions and pairs within any fixed distance each affect only $O_\beta(n^{k-1})$ placements. At this separation the decomposition is unique. An alternate primitive in a decomposition has bounded diameter and hence lies within just one of the selected shapes. Primitivity of that shape forces the whole assigned signed subset. A prescribed balanced word of size $J$ contributes $(2\rho)^{-J/2}(J/2)!/[(n-1)(n-3)\cdots(n-J+1)]$ to (2). Multiplication gives the displayed coefficient.

It suffices to discard configurations of larger cost. Near $s=0$ the aggregate weight for a single primitive is $O_\beta(n s^3)$, by the exponential shape bound. Those using at least $2D+1$ shapes weigh at most $O_\beta((n s^3)^{2D+1}\exp(C_\beta n s^3))$, by allowing all choices of distinct components. The integral estimate already used bounds this by $O_\beta(n^{-D-1/2})$. With a fixed number $k\le2D$ of shapes, larger cost entails total arity at least $2D+2k+2$ by parity. The exponential shape bound and small $s$ give total weight $O_\beta(n^k s^{2D+2k+2})$, which integrates to $O_\beta(n^{-D-1})$. Off the small neighborhood the whole integral is exponentially small by hypothesis. The same argument discards close placements at minimal cost by their lost factor of $n$.

At the unweighted parameter with this strict gap, the probability that the matching has *any* nonzero signed relation is asymptotic to $(Y_n-1)/2$. To see this, retain the separated minimal-cost words up to overall sign. Each successful word event needs its support to be matched internally. For two such words, with $k,k'$ shape translates and $J,J'$ sites, form the intersection graph of their translates and let $c$ be its number of components. For fixed shapes it permits $O_\beta(n^c)$ placements, since each intersection gives a bounded displacement. If their supports have union of size $v$, joint success has probability $O_\beta(n^{-v/2})$, or zero for odd $v$. Let $l$ of the intersection components contain no shape from the first word. Then $c\le k+l$ and $v-J\ge3l$. Hence $c-v/2<k-J/2=-D$ if $l>0$, and likewise if $l=0$ and $v>J$. Exchanging the two words handles every pair of distinct supports.

Finally, two words $F,G$ on identical support, distinct up to sign, cannot succeed together. The two nonempty signed subwords $(F+G)/2,(F-G)/2$ of $F$ would be both returning and matched internally with opposite endpoint signs, thus both digit-balanced. Decompose each into primitives. By separation and the arity bound each primitive must lie in just one original shape of $F$, and hence equals that shape with its signs. This splits the minimal multiset into two nonempty balanced multisets, each of smaller positive cost, a contradiction. The two Bonferroni inequalities now give the assertion since the unused relations already contribute $o_\beta(n^{-D})$ in expectation.
