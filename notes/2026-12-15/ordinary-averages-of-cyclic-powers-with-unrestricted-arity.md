# Ordinary averages of cyclic powers with unrestricted arity

Let $`p`$ be an odd prime, $`n=\lceil\log_2p\rceil`$, and let $`x\in\mathbb F_p^\times`$ have order at least $`n`$. Write $`Y`$ for the number of sums of subsets of $`1,x,\ldots,x^{n-1}`$, and put $`D(p)=\sqrt p/(\sqrt{\log p}\,\log\log p)`$. A site $`i`$ is an average if for some set $`I\subseteq[0,n)`$ of $`t\ge2`$ distinct indices one has

~~~math
                        t x^i=\sum_{j\in I}x^j\pmod p.
~~~

All sufficiently large primes in one set of relative density one satisfy the following statements, simultaneously in $`x,i,t,I`$. Logarithms without a subscript are natural.

* A single such relation at distance $`s=\min(i,n-1-i)`$ from the closer end gives $`Y>D(p)`$ whenever $`t\ge2^{s+1}`$. For $`t\to\infty`$ and $`s\le C\log t`$, the lower limiting exponent $`\log Y/\log p`$ is at least $`\min(1/2,1/(\lfloor C\log2\rfloor+1))`$ for every fixed $`C>0`$.
* If all but at most $`k`$ sites are averages, the arities may be different and as large as $`n`$. Either $`Y>D(p)`$ or the full list of average relations holds at a nontorsion algebraic unit of degree at most $`k-1`$. Its native subset-sum count lies between $`Y`$ and $`2Y`$. Consequently at fixed $`k\ge2`$ the lower limiting exponent is at least $`\min(1/2,1/(4(k-1)))`$. For $`k\le3`$ one has $`Y>D(p)`$.
* If all but at most $`k`$ sites admit averages using at least $`t\ge16(k+1)`$ distinct inputs, the same degree is less than $`4H_0(k+1)/\log(t/(k+1))`$ in the second alternative. Here $`H_0`$ is an absolute upper bound for the log Mahler measure of the unit. In particular the degree stays bounded even for growing $`k=O(\log t)`$.

These statements include averages using exactly half of the power list. The transfer counts distinct algebraic sums, so its cost does not depend on the binomial coefficient $`\binom nt`$.

## Preserving every averaging relation at the square-root threshold

Work on a dyad $`X<p\le2X`$ with $`X`$ a power of two. The square-root inverse provides a list of $`X^{o(1)}`$ monic irreducible algebraic unit polynomials of degree $`d<n`$ and log Mahler measure $`H\le H_0`$. Outside $`o(X/\log X)`$ primes it contains a polynomial marking every eligible $`x`$ with $`Y\le D(p)`$, meaning $`P(x)=0\bmod p`$. At these primes one can also assume every divisor $`r\ge n`$ of $`p-1`$ has $`\varphi(r)>n`$. Thus no marked polynomial in the list is cyclotomic. Take a complex root $`\alpha`$ and write $`K_j`$ for its count of distinct sums through width $`j`$. [Square-root inverse, catalogue and cyclotomic exclusion](one-distant-power-in-the-original-binary-subset-sums.md#the-endpoint-sieve)

Set $`B=\sqrt{2X}`$. Stop at the first width through $`n`$ with $`K_j>2B`$, or at $`n`$ if there is none. There are $`K\le4B`$ endpoints at that width. Choose one binary word for each, and consider all unordered pairs of different representatives. The difference at $`\alpha`$ has nonzero integral norm of log absolute value at most $`d\log(2n)+(n-1)H=O(n\log n)`$. If the $`K`$ representatives occupy at most $`K/2`$ residues at a marked root modulo $`p`$, at least $`K/2`$ unordered pairs coincide there, by Cauchy–Schwarz. Each such norm has $`O(n\log n/\log X)`$ distinct prime divisors in the dyad. For one polynomial at most $`O(Kn\log n/\log X)`$ primes can have any marked root with this loss. Summing over the catalogue costs $`X^{1/2+o(1)}`$ primes. A crossing source cannot mark $`Y\le D(p)`$ at any remaining prime, since its stopped residues would occupy more than $`K/2>B`$. Every other such source satisfies $`Y\le K_n\le2Y`$.

At every noncrossing source take one representative $`W`$ for each of its at most $`2B`$ final endpoints. For all $`1\le t\le n`$ and $`0\le i<n`$ discard the prime divisors of each nonzero norm of $`t\alpha^i-W(\alpha)`$. The same norm bound applies with $`2n`$ in place of $`n`$. This costs $`X^{1/2+o(1)}`$ primes across the entire catalogue. Any binary word with the same native value as $`W`$ agrees with it upon reduction. Therefore every equation with any specified input subset holds modulo a retained prime **if and only if** it holds at $`\alpha`$, simultaneously for every marked source. This assertion includes all the input subsets realizing a particular average. Its proof requires only the factor-two comparison of the endpoint counts. The dyadic exclusions give the asserted single density-one set.

Since $`K_n\le2B<2^n`$ at these sources for large $`p`$, the unit satisfies a nonzero signed binary difference. Trimming its initial monomial and reversing the word if needed shows that all conjugates of $`\alpha`$ and $`\alpha^{-1}`$ have modulus strictly less than two.

## Averages close to either end of the list

For a site $`i`$ near the left end use any contracting conjugate of modulus $`1/R<1`$ and put $`s=i`$. For a site near the right end use any expanding conjugate of modulus $`R>1`$ and put $`s=n-1-i`$. Both kinds exist for a nontorsion unit by Kronecker's theorem and the unit norm. Applying the embedding and bounding the $`t`$ distinct terms by the largest $`t`$ available magnitudes gives

~~~math
            t R^{-s}\le\sum_{j=0}^{t-1}R^{-j},\qquad
            s\ge J_t(R)=\frac{-\log(t^{-1}\sum_{j=0}^{t-1}R^{-j})}{\log R}.
~~~

The function $`J_t(R)`$ decreases strictly for $`R>1`$, since $`h\mapsto\log(t^{-1}\sum_{j<t}e^{-jh})`$ is strictly convex and vanishes at zero. Now $`R<2`$ gives $`s>J_t(2)=\log_2(t/(2(1-2^{-t})))`$. This is impossible for $`t\ge2^{s+1}`$. For $`s\le C\log t`$, fix any integer $`l>C\log2`$. At $`R=2^{1/l}`$ one has $`J_t(R)=(l/\log2)(\log t+O_l(1))>s`$ for large $`t`$. Hence $`R^l>2`$. At this embedding the powers at every $`l`$-th site have distinct binary sums by geometric-series dominance, reversing their order when the conjugate contracts. Thus $`2Y\ge K_n\ge 2^{1+\lfloor(n-1)/l\rfloor}`$ whenever $`Y\le D(p)`$. This proves the stated exponent.

Using the actual input mask gives a sharper integer test. At every slow multiplier, **both** inequalities below must hold for every average:

~~~math
      \sum_{j\in I}2^j>t\,2^i,\qquad
      \sum_{j\in I}2^{n-1-j}>t\,2^{n-1-i}.
~~~

Indeed either sign of $`f(h)=t^{-1}\sum_{j\in I}\exp(\pm(j-i)h)`$ defines a strictly convex function with $`f(0)=1`$. An expanding or contracting conjugate, respectively, gives $`f(h)\ge1`$ at some $`0<h<\log2`$ by the triangle inequality. Strict convexity gives $`f(\log2)>1`$. Also one can translate the entire index pattern to another window of width $`n`$, since dividing or multiplying all terms by a common power preserves the equation. Thus in the distance tests above one may use the smaller distance from $`i`$ to either end of the span of $`I\cup\{i\}`$.

There are also exclusions from other embeddings. A unit-circle conjugate forbids every nontrivial average by strictness of the triangle inequality for distinct points of the circle. Two distinct positive real conjugates $`a,b`$ also forbid every such average. Indeed $`b=a^c`$ for $`c\ne0,1`$. The function $`u\mapsto u^c`$ is strictly convex or strictly concave on the positive reals, so the same nontrivial averaging identity cannot hold at the two conjugates. This includes any reciprocal source with a positive real conjugate. These exclusions apply also to positive rational weights summing to one whenever the weighted identity lifts.

## The number and arity of the averages

At a source below the threshold choose one available average at each of the nonexceptional sites. Draw edges to all its input sites and make the other sites sinks. Any terminal component avoiding the sinks would force the complex labels $`\alpha^i`$ to be constant there, by the maximum principle applied to their real and imaginary parts. Its vertices have at least two distinct successors and the powers of a nontorsion unit are distinct, so every vertex reaches a sink. The absorption probabilities at the sinks are rational and sum to one, since they solve the unique linear system with rational transition probabilities. Each $`\alpha^i`$ is their affine combination of the sink labels. The rational affine span of the powers has dimension $`d`$, as their successive differences $`(\alpha-1)\alpha^i`$ span $`\mathbb Q(\alpha)`$ when $`d<n`$. This gives $`d\le k-1`$. [The two-sink case for midpoints](when-all-but-two-cyclic-powers-are-midpoints.md)

Dimitrov's house bound gives an expanding modulus $`R\ge2^{1/(4d)}`$. Taking every $`4d`$-th power gives at least $`2^{1+\lfloor(n-1)/(4d)\rfloor}`$ native sums. When $`d\le2`$, the signed-difference house bound leaves only $`T^2-T-1`$ and $`T^2+T-1`$ among the nontorsion units. At their reductions the count is $`F_{n+3}-1>D(p)`$ for large $`p`$. [Dimitrov's theorem](https://annals.math.princeton.edu/articles/22975) · [The quadratic classification and binary count](when-all-but-two-cyclic-powers-are-midpoints.md#the-third-exceptional-site-and-the-fibonacci-count)

For the growing-$`k`$ bound there is an eligible average within $`k`$ sites of each end. For any $`h=|\log|\sigma\alpha||>0`$ choose the corresponding end and set $`u=t/(k+1)\ge16`$, $`h_0=(\log u)/(2(k+1))`$. Using the first $`t`$ largest terms bounds the average magnitude even when the actual arity is larger, since the mean of $`1,e^{-h},\ldots,e^{-(a-1)h}`$ decreases in $`a`$. At $`h_0`$ the inequality for $`s\le k`$ fails, because

~~~math
 \frac{e^{kh_0}}t\sum_{j<t}e^{-jh_0}
 \le\frac{\sqrt u}t(1+1/h_0)
 =\frac1{\sqrt u}\left(\frac1{k+1}+\frac2{\log u}\right)<1.
~~~

Monotonicity of $`J_t`$ gives $`h>h_0`$ for every conjugate, since neutral ones are already excluded. Summing the absolute log moduli of a unit gives $`2H`$. Thus $`d<2H/h_0`$, as claimed. The unrestricted question is whether small binary support forces any of the averaging relations used here.

## A rate without excluding primes

Let $`g=(\log Y)/n`$. At **every** prime the edge condition $`t\ge2^{s+1}`$ implies, for an absolute $`c>0`$,

~~~math
                 g\ge c\frac{\log(2+\log t)}{1+\log t}.
~~~

More precisely, on every sequence with $`t\to\infty`$ and $`s\le C\log t`$ for fixed $`C>0`$, one has $`\liminf g\log t/\log\log t\ge\log2`$. For this assertion there is no assumption $`t\ge2^{s+1}`$.

It suffices to consider a subsequence with $`g\to0`$. The all-prime varying-scale inverse gives a marked nontorsion unit with $`H\le(1+o(1))g`$ and $`d/n\le(1+o(1))g/\log(1/g)`$. Its modulus and inverse modulus at each embedding are at most $`e^H<2`$ eventually. The edge argument therefore excludes the native equation for $`t\ge2^{s+1}`$. For $`s\le C\log t`$ with $`t\to\infty`$, the same argument would require a modulus or inverse modulus bounded away from one, contradicting $`H\to0`$. In either case the nonzero resultant of the marked polynomial with the averaging equation is divisible by $`p`$. Its size gives

~~~math
     \log p\le d\log(2t)+(n-1)H.
~~~

Bounded $`t`$ contradicts $`g\to0`$. When $`t\to\infty`$, divide by $`n`$. On any subsequence with $`g\log t/\log\log t`$ bounded one has $`\log(1/g)\ge(1-o(1))\log\log t`$. Substitution gives the claimed lower limit and, by decreasing $`c`$ on bounded ranges, the uniform edge bound. [All-prime degree and measure estimates](how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)
