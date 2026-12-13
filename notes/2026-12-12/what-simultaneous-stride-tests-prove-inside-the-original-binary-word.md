# What simultaneous stride tests prove inside the original binary word

At a prime $p$ put $n=\lfloor\log_2p\rfloor$ and let $Y_n(x)$ count the ordinary subset sums of $1,x,\ldots,x^{n-1}$. A set of sites is *dissociated* when distinct binary choices on it have distinct sums. A single powered reading spanning $j$ ordinary windows gives $Y_n(x)\ge Y_n(x^j)^{1/j}$ by cutting its sites among the $j$ windows. There are two different conclusions when several readings use sites inside the original window.

Fix $s\ge1$ and $g\ge2$. Suppose every union of $2s$ sets of sites whose successive gaps are at least $g$ is dissociated. The positions within each set may be irregular, and the sets may interlace. Then, for every integer $s\le u\le g$,

```math
        \log Y_n(x)\ge
        \left\lfloor\frac{n}{g+u}\right\rfloor\log\binom{u}{s}.          \tag{1}
```

In particular, for fixed $s$, $g\to\infty$ and $n/g\to\infty$, one obtains

```math
                    \log Y_n(x)\ge(1-o(1))\,\frac{s n}{g}\log g.        \tag{2}
```

The logarithmic gain over a row of length $n/g$ comes from varying its positions. The leading constant in (2) is optimal for general lists of additive steps even in $\mathbb F_p$ at this same width. If each tested row is required to be an arithmetic progression, the exact lower bound supplied by the resulting graph of allowed disagreements has logarithm between $m\log2$ and $m\log2+O_s(\log n)$, where $m$ is the largest number of sites in any tested union. In that case $m\le2s\lceil n/g\rceil$, even when all strides and all offsets are tested.

There are high-order examples with actual geometric steps satisfying the stronger irregular test. Let $H_*$ be the infimum of logarithmic Mahler measures of nontorsion algebraic units. For **each** $\epsilon>0$, $A>0$ and $0<\eta<1$, one fixed algebraic unit supplies a positive proportion of the primes in every sufficiently large dyad with a mark $x$ satisfying all of the following. Write $G=\lfloor\log n\rfloor$.

- The order of $x$ exceeds $p^{1/3}$, and $n^{-1}\log Y_n(x)<H_*+\epsilon$.
- At every integer stride $g_0\le j\le n^A$ one has $\log Y_n(x^j)\ge\log p-O_A(\log n)$, for a fixed $g_0$ depending on the chosen source.
- Every union of **two** irregular rows with gaps at least $g_0$ is dissociated in the original window. With gaps at least $G$, every such union remains dissociated anywhere among the first

```math
             N=\left\lfloor\frac{(1-\eta)G\log p}{2\log G}\right\rfloor
```

positions. Each test sums the chosen bits together in the single prime field.

If $H_*=0$, the same assertion holds for every fixed $2s$ in place of two, replacing the denominator $2\log G$ by $2s\log G$ in the enlarged window. Thus fast full-width readings and joint injectivity of many physical rows can occur together at a multiplier of arbitrarily small ordinary growth, conditional on failure of Lehmer's conjecture. Earlier joint tests read the same bits at several different multipliers, or report each residue-class sum separately. [Shared-word power readings](../2026-12-11/when-all-strides-follow-the-original-growth-rate-on-the-same-binary-word.md) · [Separate residue-class sums](../2026-12-09/when-several-small-strides-together-recover-the-original-binary-word.md)

## Varying the positions in the surviving words

A support is a union of at most $t$ rows with gaps at least $g$ precisely when every interval of at most $g$ sites contains at most $t$ support sites. Indeed, if the occupied sites are $a_1<\cdots<a_k$, the interval condition gives $a_{i+t}-a_i\ge g$. Sorting the sites by index $i$ modulo $t$ produces the rows. The converse follows by counting sites in a window.

Any two binary words each satisfying the interval condition with $t=s$ have a disagreement mask satisfying it with $t=2s$. Hence these words all have different ordinary sums. In each disjoint period of length $u+g$ choose exactly $s$ sites among its first $u$, and set all other bits to zero. The $g$ intervening zeros ensure that every interval of at most $g$ sites intersects only one occupied strip. This gives (1), and $u=\lfloor g/\log g\rfloor$ gives (2). For $s=1$ one can also count the full set of such words by the recurrence for two ones at distance at least $g$. [Separated binary words and their recurrence](../2026-12-09/how-widely-separated-ones-force-a-small-nonzero-signed-tail.md)

## An additive list attaining the leading exponent

Take $g$ distinct positive integer weights $b_i\le C_s g^s$ for which no nonempty signed sum on at most $2s$ distinct sites vanishes. For $s=1$ use $1,\ldots,g$. For $s\ge2$ take $g$ representatives of a Bose–Chowla set in the cyclic group of order $q^s-1$, with $g\le q<2g$ a power of two, and add $(2s+1)q^s$ to each representative in $[0,q^s)$. A signed zero must have equally many signs of each kind since the translation exceeds the largest possible signed sum before translation. Each side then has at most $s$ terms. The Bose–Chowla property makes these two multisets equal, which is impossible on distinct signed sites. [Scalar weights from a Bose–Chowla set](how-the-shortest-signed-relation-bounds-ordinary-subset-sums.md)

Put $B=1+2s\max_i b_i$. In the consecutive block numbered $a$ use the weights $B^a b_1,\ldots,B^a b_g$, trimming the last block at $n$. For two words whose difference has at most $2s$ sites in every $g$-window, the signed coefficient of $B^a$ has magnitude less than $B$. A zero integer reading, reduced modulo $B$ and then successively divided by $B$, makes each block coefficient zero. The choice of $b_i$ implies equality of the words.

The ordinary sums of this entire list are nonnegative integers of size at most $g\max_i b_i(B^{\lceil n/g\rceil}-1)/(B-1)$. For fixed $s$, $g\to\infty$ and $n/g\to\infty$, their number therefore has logarithm at most

```math
       \left\lceil\frac{n}{g}\right\rceil(s\log g+O_s(1))+O(\log g)
       =(1+o(1))\,\frac{s n}{g}\log g .
```

The same upper bound on the logarithm of the largest integer is $o(n)$. Thus the entire construction embeds by ordinary integer reduction at any prime of the stated natural width. Its weights are specified by blocks. The geometric realization below gives its own original-rate estimate.

For arithmetic progressions alone, let $\mathcal F$ be the collection of all tested unions and $m=\max_{I\in\mathcal F}|I|$. There are at most $n^{O_s(1)}$ such unions, since start, length and stride specify a row with at least two sites. On the binary cube draw an edge when the nonempty disagreement mask is contained in a member of $\mathcal F$. Any ordinary endpoint reading passing all these tests gives a proper coloring. The subcube on $m$ sites gives a clique of size $2^m$. In the other direction a random binary linear map to $r=m+\lceil\log_2(2|\mathcal F|)\rceil$ bits has expected number of nonzero allowed differences in its kernel at most $|\mathcal F|2^{m-r}<1$. Some map is therefore a proper coloring with $2^r$ colors. This proves the asserted bounds for the chromatic number, including all overlaps between progressions. The coloring in this argument is binary linear. An inference using special identities among the geometric prime-field weights would use additional information.

## Certifying all interlaced rows at one algebraic source

Let $\alpha$ be a fixed nontorsion unit and choose a conjugate $z$ with $r=|z|>1$. Suppose $\alpha$ has no nonzero signed relation on at most $t$ sites at any exponents. There is a constant $\delta_t(z)>0$ such that

```math
 \left|1+\sum_{i=1}^{v} e_i z^{-a_i}\right|\ge\delta_t(z)
 \quad(0\le v<t,\quad 1\le a_1<\cdots<a_v,\quad e_i=\pm1).
```

Otherwise pass to a subsequence with fixed $v$ and signs, on which each exponent is constant or tends to infinity. The bounded exponents give a limiting relation with nonzero constant term; multiplication by a power of $z$ would contradict the hypothesis. For $t=2$ every nontorsion unit qualifies and one may take $\delta_2(z)=1-r^{-1}$.

Choose $g_0$ large enough that $r^{g_0}\ge2$ and $t/(r^{g_0}-1)<\delta_t(z)$. In a normalized signed word whose nonzero sites meet the $t$-per-window condition at gap $g_0$, divide by its leading signed monomial. The terms from the last $g_0$ sites have modulus at least $\delta_t(z)$ in combination. Each preceding block of $g_0$ sites contributes at most $t r^{-h g_0}$ at block distance $h\ge1$. The total is strictly positive in modulus. Thus every such mask is natively dissociated, uniformly over its span and over its placement.

For the two-row example take a unit with $H=\log M(\alpha)<\min(\log2,H_*+\epsilon/2)$. Such a unit exists since the golden ratio already has measure below two. For general fixed $t=2s$ under $H_*=0$, take an arbitrarily small-measure unit having no signed relation of arity at most $t$. The bounded-arity power theorem gives this by replacing a starting unit of log measure $h$ by a fixed power of a generator with the same measure, at a cost $O_t(h)$. Fix this one source before sending the primes to infinity. [Avoiding all bounded-arity relations at one power](../2026-12-11/one-fixed-power-removes-every-bounded-arity-test-on-a-small-measure-line.md)

## Transferring the three observations to the same prime

The logarithm of the native count at width $n$ is at most $(n-1)H+O_\alpha(\log(2n))$. Indeed its endpoints are points of the fixed order lattice inside embedding-coordinate boxes of radii $n\max(1,|\sigma\alpha|)^{n-1}$. Enlarging by a bounded fundamental cell and dividing by the covolume gives that count. At any reducing root $x$ the count only decreases. A nonzero native signed difference at the original width has absolute norm at most $n^d e^{(n-1)H}<p$ for large $p$, where $d=\deg\alpha$. A difference vanishing at $x$ would have norm divisible by $p$. Hence the entire native partition transfers at this width, in particular for all the $t$ interlaced rows.

At every stride $j\ge g_0$ the native list at $\alpha^j$ is dissociated at arbitrary length, by leading-term dominance at $z$. For $X<p\le2X$, draw a difference $W$ of two fair words of length $n$. For unequal words and $g_0\le j\le n^A$, the nonzero integer $N(W(\alpha^j))$ has logarithmic size at most $d\log n+n j H$. Summing over dyadic primes the probability of an unequal collision at any reducing root costs $O_\alpha(1+j)$ per stride, by dividing that logarithm by $\log X$ and averaging. There are at most two possible widths in the dyad. Markov's inequality after summation in $j$ removes $O_{\alpha,A}(X/(\log X)^4)$ primes and makes all remaining collision probabilities at most $2^{-n}+O((\log X)^{2A+4}/X)$. The reciprocal lower bounds the ordinary support, as claimed.

In the enlarged window, split its $N$ sites into blocks of $G$ consecutive positions. The number of nonzero signed polynomials meeting the interval condition is at most

```math
       \left(\sum_{i=0}^{t}2^i\binom Gi\right)^{\lceil N/G\rceil}
                      \le X^{1-\eta+o(1)}
```

uniformly on the dyad, with $N=\lfloor(1-\eta)G\log p/(t\log G)\rfloor$. For each of the at most two values of $n$ one can take the largest such $N$ in the dyad. Since $G\ge g_0$ eventually, each of the actual test polynomials has nonzero native value. Its log norm is at most $d\log(N+1)+NH=(\log X)^{O(1)}$. Removing all their dyadic prime divisors therefore costs $O(X^{1-\eta/2})$ primes for sufficiently large $X$. This gives simultaneous injectivity over the enlarged physical interval.

Finally, complete splitting of the fixed normal closure has positive prime density in every sufficiently large dyad. A reduction of order at most $(2X)^{1/3}$ forces divisibility of one of the nonzero norms $N(\alpha^j-1)$, $j\le(2X)^{1/3}$. Their total log absolute value is $O_\alpha(X^{2/3})$. The order exclusions and both preceding exclusions leave a positive proportion of primes with all three properties. The resulting lower bound (2) tends to zero per site as $g$ increases; a degree-independent way to obtain these joint certificates at bounded spacing for every eligible $x$ would be needed to infer the uniform Lehmer bound by this argument.
