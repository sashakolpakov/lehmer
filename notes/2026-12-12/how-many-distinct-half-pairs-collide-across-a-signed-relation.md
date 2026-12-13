# How many distinct half-pairs collide across a signed relation

In a field let $S$ be the ordinary subset sums of $1,y,\ldots,y^{m-1}$, with $y\ne0$. Write $K=|S|$, and let $f(s,t)=s+y^m t$ on $S^2$. Suppose $F(y)=0$, where $F$ is monic of degree $e\le m$ with constant term $\pm1$ and $s$ nonzero coefficients, all $\pm1$. In characteristic zero, or in the prime field $\mathbb F_p$ with $K<p$, one has
```math
                         |f(S^2)|\le (1-2^{-s})K^2 .
```
This is a proportion of all pairs of distinct half-endpoint values, uniform in the width and in the gaps between the nonzero terms. In particular the strict binary-block loss in the [comparison at a square and its root](comparing-two-dilates-of-the-same-subset-sums-at-one-prime.md) can be replaced by an explicit factor at every sufficiently large seed width. If the seed has a relation of weight $s$, then in that proof $2\log Y_{2h}-\log Y_{4h}\ge-\log(1-2^{-s})$ for $2h\ge e$.

There is a separate estimate for the distribution over actual half pairs. For $1\le j\le e$ put $q_j=\sum_{i\ge j} F_i y^{i-j}$, the upper value at cut $j$. Suppose $k$ of the $q_j$ have all $2^k$ distinct binary sums. For independent uniform endpoints $U,V$ in $S$, let $L(U,V)=|f^{-1}(f(U,V))|$. Then
```math
       \mathbb E\log_2 L(U,V)\ge k2^{-s},\qquad
       \sum_z |f^{-1}(z)|^2\ge K^2\,2^{k2^{-s}}.
```
If the $k$ directions are linearly independent over $\mathbb Q$ in characteristic zero, the first lower bound improves to $k2^{1-s}$, and the same improvement holds in the exponent of the second. For an algebraic unit of degree $d$ the final $d$ cuts are independent: their upper tails have successive degrees $0,\ldots,d-1$ with leading coefficient one. At a prime mark the last $k$ are dissociated if there is no nonzero modular polynomial relation of degree below $k$ and coefficient height at most $s$. A nonzero signed combination of those tails has degree below $k$, with leading coefficient $\pm1$, and at most $s$ terms can contribute to each coefficient. The first estimate is the Shannon entropy of the pair conditional on its image in bits. The second measures its collision multiplicities. A bound for this mean logarithm alone does not yield the same exponential bound for $K^2/|f(S^2)|$.

## Counting the edges supplied by one cut

Shift $F$ by $m-j$ sites, so that the cut occurs immediately before site $m$. The positive and negative indicators of the shifted support give two different bit patterns on $s$ sites. Their ordinary width-$`2m`$ sums are equal. With either pattern prescribed, all other bits are free. If $s_1,s_2$ sites are prescribed in the two halves, the set of possible distinct values in half $i$ has cardinality at least $2^{-s_i}K$: any unrestricted endpoint is the sum of a free-site value and one of at most $2^{s_i}$ values on the prescribed sites. Thus the first pattern occurs in some realization of at least $2^{-s}K^2$ distinct endpoint pairs. Switching patterns sends every such pair to another in the same fiber, by the fixed vector $(-y^m q_j,q_j)$, up to an overall sign. If $q_j\ne0$ these are distinct directed edges, with one source for each such pair.

For $j=1$ the lower part is the isolated nonzero constant term times $y^{m-1}$, so $q_1\ne0$. Edges for this single direction form paths inside the fibers. There is no cycle in characteristic zero; in the prime field a cycle would require all $p$ possible second coordinates in $S$. Thus the number of nonempty fibers is at most $K^2$ less the total number of edges for this cut. This proves the cardinality bound.

## An entropy bound for the number of edges

For a finite nonempty set $B$ in an abelian group and dissociated directions $v_1,\ldots,v_k$ we have
```math
                   \sum_i |B\cap(B+v_i)|\le |B|\log_2 |B|.
```
Let $W$ be uniform in $B$ and $Z_i$ independent fair bits, independent of $W$. The entropy gain from adding $Z_i v_i$ is $1-|B\cap(B+v_i)|/|B|$ bits. Indeed the conditional entropy of the bit, given the sum, equals one bit exactly at the overlap and zero elsewhere, and the probability of the overlap is its cardinality divided by $|B|$. This gain can only decrease after convolving the law of $W$ with another independent variable, by data processing for the mutual information with $Z_i$. Hence the final entropy of $W+\sum_i Z_i v_i$ is at most $\log_2|B|+k-\sum_i |B\cap(B+v_i)|/|B|$. It is at least $k$ by dissociation and conditioning on $W$. Rearranging proves the inequality.

For linearly independent directions over $\mathbb Q$ the factor on the right can be halved. Partition $B$ into cosets of the subgroup they generate, each identified with $\mathbb Z^k$. On any coordinate line with $l\ge1$ occupied points there are at most $l-1\le l\log_2(l)/2$ edges. For a uniform point in a coset section, the average log line size for coordinate $i$ is its conditional entropy given all other coordinates. Summing these conditional entropies gives at most the total entropy by the chain rule. Sum over cosets and use that every section has cardinality at most $|B|$.

In each ordinary fiber use the second-coordinate values as $B$, and use the $k$ dissociated cuts as directions. The edge lower bound per cut, summed over all cuts and fibers, gives at least $k2^{-s}K^2$ edges. Applying the upper bound fiber by fiber proves the claimed mean log bound. Jensen's inequality gives the second moment since the mean fiber size for a uniform input pair equals $K^{-2}\sum_z |f^{-1}(z)|^2$.
