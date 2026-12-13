# One balanced subset-sum count for the cube collision

Let $`g_0,\ldots,g_{n-1}`$ be any list in an abelian group. For a subset $`A`$ put $`s(A)=\sum_{j\in A}g_j`$. Let $`C_n`$ be the probability that two independent uniform subsets have the same sum. Put $`t=\lfloor n/4\rfloor`$ and define $`D_n`$ by drawing an ordered pair of **disjoint** uniform $`t`$-subsets and asking whether their sums agree. Along any sequence of such lists with $`n\to\infty`$,

```math
                  C_n=\exp(-o(n))\quad\Longleftrightarrow\quad
                  D_n=\exp(-o(n)).
```

In particular, a uniform exponential upper bound on the disjoint-pair fraction suffices for a uniform exponential upper bound on the original collision probability. The rates in these two upper bounds can differ. The equivalence allows repeated group elements and arbitrary torsion.

## Passing from the collision to a single intersection size

If $`A,B`$ are independent uniform subsets, conditional on $`|A\setminus B|=|B\setminus A|=t`$, the two differences are uniform disjoint $`t`$-sets. The probability of the conditioning event is

```math
          w_n=2^{-n}\binom n{2t}\,2^{-2t}\binom{2t}{t}\asymp n^{-1}.
```

Since the intersection cancels, $`C_n\ge w_n D_n`$. This proves one implication.

For the other, write $`\mu(y)=2^{-n}\#\{A:s(A)=y\}`$. Then $`C_n=\sum_y\mu(y)^2\le\max_y\mu(y)`$. If $`C_n=\exp(-o(n))`$, one fiber has size $`2^n\exp(-o(n))`$. Some cardinality $`k`$ retains at least a $`1/(n+1)`$ fraction of it. This gives a family $`\mathcal F`$ of $`k`$-subsets of size $`2^n\exp(-o(n))`$, all with the same sum. Thus $`k=n/2+o(n)`$ by the binomial entropy bound, and the density of $`\mathcal F`$ in that layer is $`\exp(-o(n))`$.

Apply the Frankl–Rödl supersaturation theorem with intersection size $`k-t`$. This number is $`n/4+o(n)`$ and stays a positive linear distance from both possible extremes. For every fixed small $`\epsilon>0`$ the fraction of all ordered layer pairs of this intersection size having both members in $`\mathcal F`$ is at least $`(1-\epsilon)^n`$ for sufficiently large $`n`$. Subtracting their common intersection gives a balanced relation. Each ordered disjoint pair $`U,V`$ has exactly $`\binom{n-2t}{k-t}`$ possible common intersections to add back. Therefore $`D_n\ge(1-\epsilon)^n`$. Letting $`\epsilon`$ be arbitrarily small proves the equivalence. [Frankl–Rödl supersaturation, Theorem 1.1 as stated by Keevash and Long](https://people.maths.ox.ac.uk/keevash/papers/fvvi.pdf#page=1).

## Application to the native prime-period cube

Use $`n=p`$ and $`g_j=\zeta_p^j\bmod P(\zeta_p)`$. The desired bound concerns the fraction of ordered disjoint $`\lfloor p/4\rfloor`$-sets $`U,V`$ such that

```math
          \sum_{j\in U}\zeta_p^j-\sum_{j\in V}\zeta_p^j
                       \in P(\zeta_p)\mathbb Z[\zeta_p].
```

A fixed positive loss in the exponent at one test prime for each input would give the Mahler gap by the cube criterion. There is an equivalent version using only ordinary polynomial division. At a good test prime in the one-layer window $`p\asymp d\log^{10}(3d)`$, use $`n=(p-1)/2`$. The two consecutive length-$`n`$ blocks have the same collision probability $`C_n`$ by translation of the exponents. Independence gives $`C_p\ge C_n^2/2`$ by requiring both block differences and the final singleton difference to vanish separately. Conditioning on the other blocks gives $`C_p\le C_n`$, since the difference of two independent identically distributed random sums has its largest atom at zero by Cauchy–Schwarz.

Within this block equality in the quotient means exactly $`P\mid F`$ in $`\mathbb Z[X]`$, where $`F`$ is the difference polynomial. Indeed for a root $`\alpha`$ of $`P`$ its nonzero value would have absolute norm at least $`R_p=|\mathop{\mathrm{Res}}(P,\Phi_p)|`$ by the quotient relation. The signed coefficient list gives the strictly smaller bound $`n^d M(P)^{n-1}`$ at those primes, using $`\log R_p\sim p\log M(P)`$ and $`d\log p=o(p\log M(P))`$. Thus at these primes a single fixed composition of ordinary integer polynomials suffices: $`\lfloor n/4\rfloor`$ coefficients equal to each sign, all others zero. Uniform exponential rarity of divisibility in this class remains open. [Prime window and dense-prefix norm argument](counting-integer-cube-pairs-in-a-prime-period-ideal.md#passing-to-the-finite-prime-period-quotient).

There is an unconditional concentration bound on the full $`C_p`$ from this interval alone. Write $`b=\lfloor n/d\rfloor`$. Each consecutive block of $`d`$ powers of $`\alpha`$ is a basis of $`\mathbb Z[\alpha]`$, since $`\alpha`$ is a unit and multiplication by it is unimodular. On the dual torus let $`f_i`$ be the squared characteristic function for the binary choices on block $`i`$. In its basis coordinates this is $`\prod_{j=1}^d\cos^2(\pi x_j)`$. Dropping the leftover factors, then applying Hölder to the $`b`$ blocks with normalized Haar measure, gives

```math
      C_p\le C_n\le\int\prod_{i=1}^b f_i
       \le\prod_{i=1}^b\left(\int f_i^b\right)^{1/b}
       =\left(4^{-b}\binom{2b}{b}\right)^d .
```

Thus the collision exponent is at least $`(d/2)\log b-O(d)`$ before exploiting any particular relations between the bases. Arbitrary lists consisting of $`b`$ identical copies of one basis attain the Hölder bound exactly. A rate proportional to $`p`$ therefore needs information about how the bases of powers change from block to block.

## A noncrossing matching on the full cycle

On the full $`p`$ sites choose $`2t`$ positions uniformly, with the natural linear order $`0,\ldots,p-1`$, then take a uniformly random noncrossing perfect matching of those positions. Write $`E_p`$ for the probability of

```math
                         \sum_{(i,j),\ i\lt j}(g_i-g_j)=0.
```

There is no random choice of signs here: every arc contributes its left endpoint positively and its right endpoint negatively. A matching is equivalent to a word with $`t`$ letters of each sign whose partial sums are nonnegative. Pair each minus with the most recent unmatched plus. Among balanced words on a given support, the fraction that have nonnegative partial sums is $`1/(t+1)`$ by the Catalan formula. Each balanced word on all $`p`$ positions has a cyclic rotation with nonnegative partial sums, obtained by cutting just after a minimum. All its rotations preserve the zero condition because multiplying by $`\zeta_p`$ rotates the residues. Double-counting rotations of successful words therefore gives

```math
                  \frac{t+1}{p}D_p\le E_p\le(t+1)D_p .
```

Consequently it suffices to bound this one probability for noncrossing matchings exponentially. For a Salem input with real root $`\alpha>1`$, each ordinary arc value $`\alpha^i-\alpha^j`$ is strictly negative. Such a matching can only succeed through a congruence in the cyclotomic quotient: its ordinary difference polynomial never vanishes at $`\alpha`$. The rotation argument uses the full cycle. It does not preserve ordinary polynomial divisibility on a shorter interval.

## A sufficient test using disjoint switches

In the full list choose $`k`$ disjoint pairs of positions. Suppose the differences of their group elements are dissociated, meaning all their binary subset sums are distinct. Then $`C_n\le(5/8)^k`$. For each pair, expose how many of its two sites each of the two words uses. At least one word uses exactly one site with probability $`3/4`$, independently across the pairs. On every such pair reserve one of its still fair choices, revealing the other word there if necessary. Conditional on all exposed information, the difference of the two word sums is a fixed shift plus a binary subset sum of the reserved differences, possibly with their signs reversed. These subset sums remain distinct. With $`j`$ reserved choices the conditional zero probability is at most $`2^{-j}`$. Averaging for $`j\sim\mathrm{Bin}(k,3/4)`$ proves the bound. One matching with $`k\ge c n`$ would give the target exponent $`c\log(8/5)`$. Its existence for the native lists is unproved.
