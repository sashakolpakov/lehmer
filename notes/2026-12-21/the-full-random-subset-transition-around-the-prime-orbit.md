# The full random subset transition around the prime orbit

## A finite experiment

Take an $n$-bit prime $p$ and $x$ of order $r\ge n$ in the prime field. Put $\lambda=\ln p$. Write $s$ for the log number of ordinary binary subset sums on the first $n$ powers divided by $n$. Assume $s\to0$ and $`s/h_n\to1`$, where $`h_n`$ is the least positive log measure of a nontorsion unit through degree $n$. In particular the assumptions hold at every minimizing pair outside a set of dyadic indices of density zero if uniform exponential growth fails.

At width $m$ use a random ordering of $[0,m)$, obtained by independent continuous uniform marks. Keep the first $k$ positions in this ordering. Use independent fair bits on them and zero elsewhere. Read the sum at $x$ for $b=1$, or at $x,x^{-1}$ simultaneously with the same bits for $b=2$. Write $`\mu_b`$ for the conditional law given the retained positions. The statements hold also for independent uniform digits from any $a$-element alphabets in $`\{0,\ldots,B\}`$ on the retained sites, for fixed $2\le a\le B+1$. The alphabets may be chosen after the set is seen. Put $K=k\ln a$ and use any Rényi entropy $`H_*`$ from log support through negative log largest atom.

**Every such pair.** For any sequence of widths with $ms/\lambda\to\infty$, or with $m$ a positive multiple of $r$,

~~~math
        \boxed{\displaystyle
        H_*(\mu_b)=\min(K,b\lambda)+o(\lambda),
                            \qquad b=1,2.}                            \tag{1}
~~~

At any fixed additive tolerance $\epsilon\lambda$ the exceptional probability is at most $`e^{-c_\epsilon\lambda}`$ for all sufficiently large inputs. At that width this holds simultaneously for all $k$, alphabets and both readings. The multiple-of-$`r`$ case includes a random subset of the **entire multiplicative subgroup**, regardless of the size of the subgroup relative to $\lambda/s$.

**All widths at many minimizing primes.** Suppose uniform exponential growth fails. At $n=2^j$ outside a set of $j$ of density zero, choose any native minimizing unit at width $n$. There are $2^{n-o(n)}$ different $n$-bit primes with a reduction $x$ of that unit attaining the original minimum. They can be chosen with $r>p^{0.49}$. At these pairs,

~~~math
        \boxed{\displaystyle
        H_*(\mu_b)=\min(K,ms,b\lambda)+o(\lambda),
                              \qquad b=1,2,}                          \tag{2}
~~~

uniformly for $m\ge n$. More precisely, let $N=N(n)\ge n$ be any finite bound with $\ln\ln(3N)=o(n)$. For each such pair, with probability tending to one the estimates hold with **one set of marks** simultaneously over $n\le m\le N$, all $k$, both readings and all alphabets. For a fixed tolerance $\epsilon\lambda$ the failure probability is at most $`e^{-c_\epsilon\lambda}`$. One can take $N=p$, for example. The statement concerns probability at each prime. It imposes no common success event across different primes. The error scale is $\lambda$, so (2) concerns the transition at widths of order $\lambda/s$ and beyond.

For example, take a random ordering of the positions in one full period. After about $`\log_2 p`$ positions the largest mass of a binary sum is $p^{-1+o(1)}$. At about $`2\log_2p`$ positions the largest joint mass is $p^{-2+o(1)}$. In (2) the same two assertions hold at arbitrary real multiples of the corresponding saturation widths greater than one. The [general bound for ideals](ordinary-subsets-beyond-the-first-saturation-width.md#the-bound) allows a loss between integer multiples.

## Transferring a short interval to a much longer list

By [the lift at a single prime](one-random-set-of-powers-for-all-ideal-quotients.md#at-a-single-prime) we can take a nontorsion unit $\beta$ of degree $d$ reducing to $x$, with minimal polynomial $P$, $H=\ln M(\beta)\sim s$, $`d+E_P(n)=o(ns)`$, and with $\beta\mapsto\beta^{-1}$ inducing an involution $\iota$. The log shift excess $`E_P`$ is as in that theorem. In particular $rH\ge 2\lambda-o(\lambda)$ since $\beta^r-1$ belongs to the joint ideal of index $p^2$ and has absolute norm at most $2^d e^{rH}$. For both readings put

~~~math
              M=\min(mH,b\lambda),\qquad \sigma=M/m,\qquad
                    w=\lfloor M/H\rfloor .
~~~

First take $mH\gg\lambda$ so $M\asymp\lambda$, $w\sim M/H$, and $\sigma\to0$. The case $mH=o(\lambda)$ in (2) follows from the native support bound in [the ideal quotient theorem (4)](one-random-set-of-powers-for-all-ideal-quotients.md#the-sharp-density-for-a-typical-mask) since $m\ge n$.

For a fixed vector dimension $h$ take any fixed finite set of integer directions in $\mathbb Z^h$, and at each site $i$ specify any sublist of rational rank $`d_i`$. Let $`y_i`$ denote the residue $x^i$ or the pair $(x^i,x^{-i})$. For each listed direction $v$ independently offer a Poisson number of copies of $`v y_i`$ of mean $`\delta\sigma/p_0`$. Given the counts, keep each copy independently with probability $`p_0=\exp(-L/\delta)`$. Write $F$ for the entropy of the sum given the counts, averaged over the counts.

We will prove the [vector probe condition (3)](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#changing-directions-of-independent-probes) at this $\sigma$. Namely for every $\epsilon>0$ on a further subsequence of any subsequence one can fix $L>0$ so that for all sufficiently small fixed $\delta>0$,

~~~math
              F\ge \sigma\sum_i d_i-\epsilon M-o(M).                  \tag{3}
~~~

Consider an auxiliary random selection of sites $J$, independent of all counts. Suppose $`|J|=(1+o(1))w`$ and

~~~math
 \begin{aligned}
    \max_i\Pr(i\in J)&\le (1+o(1))w/m,
    \\ \mathbb E\sum_{i\in J}d_i &\ge(w/m)\sum_i d_i-o(w).
 \end{aligned}                                                       \tag{4}
~~~

Assume that for any fixed bound on the absolute digits, the number of different native sums on $J$ giving a single reduced value is at most $e^{o(M)}$ uniformly. For the native sums we may use any distinct nonnegative integral exponents giving the indicated reduced positions. This allows unwrapping a cyclic interval in the group even when it crosses the last exponent.

Write $`u=\delta\sigma/p_0`$. As a function of the common Poisson intensity $u$, $F=F(u)$ has derivative equal to the sum of expected entropy increments $`g_{i,v}`$ from offering one additional coin on each direction. These increments are nonnegative and nonincreasing under adding more independent coins since each is the information about the coin in the new sum. Thus $`u\sum g_{i,v}\le F(u)`$, as in [the Poisson comparison (4)](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#changing-directions-of-independent-probes).

Add an independent experiment on $J$ with mean count $`u'=\delta'H/p_0`$ and the same coin probability. Let $`F_J`$ denote its standalone conditional entropy for fixed $J$. By conditioning on the old coins, then bounding each extra increment by its initial value,

~~~math
  \mathbb E_J F_J
       \le F(u)+u'\sum_{i,v}\Pr(i\in J)g_{i,v}
       \le \big(1+(1+o(1))\delta'/\delta\big)F(u).                     \tag{5}
~~~

The small probability of membership in $J$ cancels the increase in intensity. This works without a bound on $m/w$.

Apply the native vector probe condition on $J$ at $\sigma'=H$ with small tolerance $\eta>0$. It holds for arbitrary sets of exponents since its scalar input holds on arbitrary sets and the remaining steps change only the directions. Take $\delta'=c\delta$ with small fixed $c>0$, and $`L=L_{\rm native}/c`$ so the coin probabilities agree. Trim counts to one per site and direction at an expected entropy cost $`O_{\delta',p_0,h,\mathcal A}(w H^2)=o(M)`$, where $\mathcal A$ is the original direction list. Indeed each deleted copy costs at most $\ln2$, given the counts. The remaining native sums in each coordinate have bounded digits, so the fiber assumption costs $o(M)$ more on passing to the reduced sum. Restoring the trimmed copies cannot lower entropy. Thus

~~~math
       F_J\ge H\sum_{i\in J}d_i-\eta M-o(M).
~~~

Average over $J$ and use (4)–(5). This gives (3) by choosing $c,\eta$ sufficiently small since $`\sigma\sum_i d_i\le hM`$.

For (1), if $ms/\lambda\to\infty$ take $J$ uniformly among ordinary intervals of length $w$. Its maximum inclusion probability is $w/(m-w+1)$ and only the first and last $w$ positions can fall short of $w/m$, so (4) holds. For $m$ a multiple of $r$ choose instead a uniformly rotated interval of length $w$ modulo $m$. Its reduced weights occur on consecutive exponents, possibly continuing past $m-1$ since $x^m=1$. In either case the required fiber bound follows from [the interval estimate](ordinary-subsets-beyond-the-first-saturation-width.md#how-much-it-costs-to-specify-the-quotient) with reference width $w$ and ideal of index $p^b$. Indeed $wH\le b\lambda$ and $`d+E_P(w)=o(wH)`$ by concavity from $n$. One may translate each interval to start at zero.

## Returning to the ordering of sites

Given (3), the [largest fiber calculation (5)–(7)](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#many-words-in-one-fiber) applies to the group of the observations. Here is the precise use. Take $`k_0`$ nearest to $M/\ln a$, a uniform $`k_0`$-set and $`N_*`$ the maximum fiber count over all allowed alphabets and targets. The many-word entropy identity, exchangeable prefix bounds and transfer of the independent probes use only $`k_0/M`$ tending to a positive finite limit, $M\to\infty$, $M/m\to0$ and the probe inequality for the finite lists of difference directions. The bound $O(M)$ on the entropy of the short block sum follows also from the size of the group in fixed dimension. No restriction on $\ln m$ in terms of $M$ is necessary. In the prefix entropy subtraction the $\ln m$ per letter cancels, and $`\ln(k_0!\binom{m}{k_0})=k_0\ln m+O(k_0^2/m)`$.

Consequently for any fixed $`0<z<1`$ the rank count in that proof gives

~~~math
  \ln\mathbb E N_*^z\le
    \max_{0\le u\le1}
           \{k_0\ln(1+(a^z-1)u)-zMu\}+o(M)
                    \le O_a(z^2M+z)+o(M).
~~~

Choose $z$ sufficiently small and apply Markov. Except with probability $e^{-c M}$ the maximum fiber at $`k_0`$ has log count at most any prescribed positive multiple of $M$. All smaller sets in the ordering have the same upper bound on log count by fixing the omitted digits. For larger sets use the peak mass bound at $`k_0`$ and convolution. This proves the required lower bound $\min(K,M)-o(M)$ with exponentially small exceptions at each fixed tolerance. For the upper bound on log support use $K,b\lambda$ and also the native bound $mH+o(M)$ when $mH\le b\lambda$. This proves (1), and reduces (2) for one width to finding the sets in (4).

## Selecting primes for wrapped intervals

Under failure, at $n=2^j$ outside a set of density zero we have $`s\sim h_n`$, and all native minimizing units have $H\sim s$, $`d+E_P(n)=o(ns)`$ and $d\ln n=o(n)$. The first estimates follow from [the regular indices and native excess estimates](a-larger-range-for-the-box-of-middle-powers.md#summing-at-the-original-minima). For the last one we may discard indices with $`j(\sigma_j-\sigma_{j+1})>1`$ for the native minimum $`\sigma_j`$. Their reciprocal sum is finite by telescoping, and on the remaining regular indices $`d/n\ll (\sigma_j-\sigma_{j+1})s^{1/3}/\ln(1/s)`$ by those estimates.

Fix any such native minimizer $\beta$. The [uniform prime argument](../2026-12-19/the-original-prime-width-at-almost-every-dyadic-scale.md#exact-comparison-and-the-exceptional-set) gives $2^{n-o(n)}$ different $n$-bit primes with a root of $P$. Indeed the log field discriminant and $d\ln d$ are $o(n)$, so the factor $a$ there is at least $2^{-o(n)}$, and at most $d$ degree-one primes lie over a rational prime. The root preserves the whole partition at width $n$ by the norm bound $`n^d e^{nH}<2^{n-1}`$. The same theorem identifies the minima. Omit primes dividing the norms of any $\beta^i-1$ with $1\le i\le 2^{0.49 n}$. Their number is at most $2^{0.98n+o(n)}$ by the bound $d\ln2+iH$ on each log norm. At every remaining prime every such root has order $>p^{0.49}$.

We show how to keep $2^{n-o(n)}$ of the primes so that (4) works in (2) also when $mH\asymp\lambda$. Write $`\lambda_0=n\ln2`$. Fix temporarily $C>1$, an integer digit bound $D>0$, and $`0<\eta<1/2`$. Test all $`n\le m\le C\lambda_0/H`$ simultaneously. There are only polynomially many positions by the [degree bound (3)](the-second-term-in-the-fourth-root-bound.md#the-degree-and-discriminant). For bounded digits on a union of at most four intervals of total length $l$, the number of distinct native sums is at most

~~~math
                         \exp(lH+o(n)).
~~~

Indeed use the embedding box on each interval after shifting it to zero, with radius $`O_{C,D}(m)\max(1,|\gamma|)^{l'}`$ for length $l'$ at a conjugate $\gamma$. Cells of diameter below one in each coordinate distinguish the readings by the integral norm, and $d\ln m=o(n)$. Also any nonzero reading on $[0,m)$ has absolute norm with logarithm $`O_{C,D}(n)`$, so rules out only $`O_{C,D}(1)`$ different $n$-bit primes if it is required to remain nonzero at every root.

* For $b=1$, allow every cyclic interval in $[0,m)$ of length at most $`(1-\eta)\lambda_0/H`$. Viewed in ordinary exponents, it is a union of at most two intervals. Require all nonzero native differences for digits bounded by $D$ there to stay nonzero at every root modulo the prime. By the two counts above at most $2^{(1-\eta)n+o(n)}$ primes are lost.
* For $b=2$, choose a cyclic interval $A$ in $[0,\lfloor m/2\rfloor)$ of length at most $`(1-\eta)\lambda_0/H`$ and put $J=A\cup(m-1-A)$. For a native difference $y$ on $J$ consider
  $`y_\pm=y\pm\beta^{m-1}\iota(y)`$. Each has a representation on $J$ with symmetric or antisymmetric coefficients of magnitude at most $4D$. Its value is determined by the native reading $v$ of these coefficients on $A$, since $`y_\pm=v\pm\beta^{m-1}\iota(v)`$. The number of possibilities for each sign is thus at most $`\exp(|A|H+o(n))`$. Require all nonzero such values to remain nonzero at every root. Again at most $2^{(1-\eta)n+o(n)}$ primes are lost. If $y$ vanishes at both $x,x^{-1}$, both $`y_\pm`$ vanish at $x$, forcing $`y_\pm=0`$ natively and hence $y=0$.

The counts include all intervals and widths since there are only polynomially many. The two families can be used simultaneously. By successive fixed tolerances we may take $C,D\to\infty$ and $\eta\to0$ sufficiently slowly, retaining $2^{n-o(n)}$ primes. For $b=1$ take a uniform rotation of an interval of length $`\min(m,\lfloor(1-\eta)\lambda_0/H\rfloor)`$. For $b=2$ use a uniform rotation in the left half of length $`\min(\lfloor m/2\rfloor,\lfloor(1-\eta)\lambda_0/H\rfloor)`$ and then reflect it as above. These give (4), since in the second case every site except a possible center has the same inclusion probability. The fiber bound is exact injectivity for each fixed digit bound. This completes (2) at any one width. The bounds at fixed tolerance are uniform over the primes retained and the width by applying the argument to any violating sequence and taking subsequences on which $mH/\lambda$ tends to a finite limit or infinity.

## One ordering for all widths in the stated range

Fix a small $\eta>0$. Use all widths up to $\lceil\lambda^2\rceil$ and then a geometric grid with consecutive widths $`m_0,m_1`$ satisfying $`m_1/m_0\le1+2\eta`$, ending at $N$. There are $e^{o(\lambda)}$ grid points. For two successive grid points above that initial range and $`m_0\le m\le m_1`$ the first $k$ marked sites of $[0,m)$ include the first $k'$ sites of $`[0,m_0)`$ in their mark ordering, where $k'$ counts those below $`m_0`$ among the first $k$ in $`[0,m_1)`$. For $`k\le k_*=\lceil2\lambda/\ln a\rceil`$ we have simultaneously

~~~math
                           k'\ge k-O_a(\eta\lambda)
~~~

except with probability $`e^{-c_{\eta,a}\lambda}`$ on each grid interval. Indeed it suffices to count the sites lost at $`k_*`$, by monotonicity. Sampling without replacement gives a hypergeometric count of mean at most $`2\eta k_*`$. For an explicit bound the chance of losing at least $l$ sites is at most $`\binom{k_*}l(2\eta)^l`$ by choosing their ranks. Take $`l=\lceil8\eta k_*\rceil`$ for small $\eta$.

Use the lower bound at $`m_0,k'`$ and convolution. The cap $\min(ms,b\lambda)$ varies by $O(\eta\lambda)$ across a grid interval. For $`k>k_*`$ the lower bound at $`k_*`$ suffices. The upper bound at every intermediate width follows directly from the native count, $K$ and $b\lambda$. A union bound over the grid and the two readings, taking $\eta$ small in terms of the desired tolerance, proves (2).

## What remains for the growth problem

These conclusions force a simultaneous phenomenon under failure. At an original minimizing width the first $n$ consecutive positions have only $\exp(o(n))$ readings. For $2^{n-o(n)}$ primes realizing that same partition, a random choice of $n$ positions in any prefix starting at the saturation width $\lambda/s$ already has maximum fiber size $\exp(o(n))$ with high probability. This follows from (2) with $a=2$, $K=n\ln2=\lambda+O(1)$. A contradiction to this coexistence would suffice for a positive gap. The proof does not give that contradiction.
