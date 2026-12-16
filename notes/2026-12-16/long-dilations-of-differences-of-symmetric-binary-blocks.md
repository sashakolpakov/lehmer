# Long dilations of differences of symmetric binary blocks

Let $p$ be prime, $n=\lceil\log_2p\rceil$ and $x\in\mathbb F_p^\times$ of order at least $n$. Let $Y$ count all sums of subsets of $1,x,\ldots,x^{n-1}$. For $1\le b\le n$, let $P_b(x)$ consist of the values of every binary word on $[0,b)$ symmetric about $(b-1)/2$, allowing zero digits at either end. Put $D_b(x)=(P_b(x)-P_b(x))\setminus\{0\}$. A hit at lag $j$ and widths $b,b'$ means that

~~~math
                        D_b(x)\cap x^j D_{b'}(x)\ne\varnothing .
~~~

This allows all four constituent words to be chosen after the prime, multiplier and lag are known. In the centered geometric-sum test only individual progressions were available. The following conclusions concern the original consecutive powers. In particular they also apply to multipliers passing all those geometric-sum tests. [Centered geometric sums and the earlier restriction](../2026-12-15/affine-lines-through-sums-of-two-original-powers.md#a-sufficient-finite-group-problem-at-power-sized-windows)

There is a set of primes of relative natural density one on which the following hold simultaneously at every sufficiently large prime and every eligible $x$.

1. If $b,b'\le\lfloor n/2\rfloor$, one hit at $1\le j\le p^{1/6}$ with $2j\ne b-b'$ gives $Y\ge 2^{s_{\rm nr}n}$, where $0.40361289\le s_{\rm nr}<0.405686$ is the infimum of the binary support rate in base two at nonreciprocal nontorsion algebraic units.
2. If $b+b'\le 4n/5$, one hit at $n+4n\log n<j\le p^{1/6}$ gives

   ~~~math
        K_{n-1}(x)>\frac{\sqrt p}{\sqrt{\log p}\,\log\log p}.
   ~~~

   Here $K_{n-1}$ is the reciprocal probability of equality of two independent fair binary sums on the first $n-1$ powers. In particular $Y\ge K_{n-1}$. The same conclusion holds when $b+b'\le n/2$ and $j$ is any power of two with $n+4n\log n<j\le p^{3/5}$.
3. Put $s=\log_2 3$. If $Y<2^{s_{\rm nr}n}$, then for any $b,b'\le\lfloor n/2\rfloor$ and every integer $1\le J\le p$,

   ~~~math
      \sum_{\substack{1\le j\le J\\2j\ne b-b'}}
          |D_b(x)\cap x^jD_{b'}(x)|
         \le |D_b(x)|\,|D_{b'}(x)|
                     (n^2 J+J^2)\,p^{-1+o(1)}.                         \tag{1}
   ~~~

   The error is uniform. Each $|D_b(x)|\le Y^{s/2}$ in this range. For any predetermined schedule of lags on each prime dyad, $n^2 J+J^2$ in (1) may be replaced by $\sum_{j\text{ scheduled and }j\le J}(n^2+j)$ when counting only the scheduled lags. The density-one set may depend on that schedule.

The first item allows a fixed factor in front of $p^{1/6}$ since its proof has a strict exponent margin. The estimates establish exponential growth at a hit. Whether the additional hits must occur at every remaining slow multiplier is open.

## Source and size of a difference set

Work on dyads $X=2^{n-1}<p<2X$. Apart from $o(X/\log X)$ primes, each nonzero multiplier with $K_{n-1}(x)\le\sqrt p/(\sqrt{\log p}\log\log p)$ admits a marked monic irreducible unit polynomial from a common list of size $X^{o(1)}$. Each listed degree $d$ is at most $n$, and its log Mahler measure $H$ has an absolute upper bound. After removal of another density-zero set, an eligible mark cannot be cyclotomic. Indeed at retained primes every divisor $r\ge n$ of $p-1$ has $\varphi(r)>n$. [Square-root catalogue](../2026-12-11/four-of-six-consecutive-powers-give-a-multiplier-with-many-binary-sums.md#transfer-from-a-complex-conjugate-to-the-finite-field) · [Order exclusion and marked source at the original width](../2026-12-15/one-distant-power-in-the-original-binary-subset-sums.md#the-endpoint-sieve)

At a mark with $Y<2^{s_{\rm nr}n}$ the same catalogue applies, since $K_{n-1}\le Y$. On a density-one set one can take its root $\alpha$ reciprocal, with exactly $Y$ distinct native binary endpoints at width $n$. For each source stop when the native support first exceeds $2^{s_{\rm nr}n}$, or at width $n$ if it never exceeds this threshold. The stopped set has at most $2\cdot 2^{s_{\rm nr}n}$ entries. Delete the prime divisors of the norms of its nonzero pairwise differences; the log cost across the catalogue is $X^{2s_{\rm nr}+o(1)}=o(X)$. Thus every full-width native set at a retained slow mark agrees in size with the modular set. The definition of $s_{\rm nr}$ excludes a nonreciprocal source. [Nonreciprocal rate and stopping argument](../2026-12-15/strides-without-distant-power-quotients-of-ordinary-binary-words.md)

At a reciprocal source write $\iota(\alpha)=\alpha^{-1}$. Every native element $u$ of $P_b-P_b$ satisfies $\iota(u)=\alpha^{1-b}u$. Thus $u=\alpha^j v$ for nonzero differences of widths $b,b'$ implies $2j=b-b'$. Further, for $2b\le n$ the map $(u,v)\mapsto u+\alpha^b v$ is injective on $(P_b-P_b)^2$: applying $\iota$ to any collision and using the common center yields the same equality with $\alpha^{-b}$ in place of $\alpha^b$. Its output belongs to the signed full-width cube because the two supports are disjoint. The signed cube has at most $Y^s$ values at this native source. Indeed it is a translate of the double sumset of the binary cube image, and the binary face bound gives $|A+A|\le |A|^{\log_2 3}$. Consequently $|D_b(\alpha)|\le Y^{s/2}$. These arguments also cover $b=1$. [Sharp binary-to-ternary comparison](../../research/lehmer-mahler-measure/sharp-comparison-of-digit-alphabets-for-subset-sums.md#counting-the-larger-words)

For every reciprocal listed source whose native support at width $n$ is below the nonreciprocal cutoff, remove the prime divisors of the norms of all nonzero pairwise differences between distinct native elements of $P_b-P_b$, including zero. Do this for every $b\le n/2$. At each source there are $O(n2^{s s_{\rm nr}n})$ tests. Each norm has logarithm $O(n\log(2n))$, using signed representatives of width at most $n$. Since $s s_{\rm nr}<0.644$, this deletion again has total log cost $o(X)$. We may therefore use the actual observed cardinalities $|D_b(x)|=|D_b(\alpha)|$.

## Counting every ratio and lag

For eligible reciprocal sources and widths as in (1), choose one signed polynomial representative of each distinct native nonzero difference. Write $u,v$ for the corresponding values at $\alpha$. When $2j\ne b-b'$, $u-\alpha^jv$ is nonzero and its absolute norm has logarithm

~~~math
           \le d\log(2n)+(n+j)H\ll n^2+j .
~~~

For fixed $u,v,j$, the weight $\log p$ of a bad prime is bounded in total by this log norm. Even if counting every root at such a prime separately, there are at most $n$ per source. At a fixed retained source each point of $D_b(x)\cap x^jD_{b'}(x)$ supplies a native pair counted this way.

For clarity divide the sum of incidences at a given source and pair of widths by their two native cardinalities before summing the norm bound. The resulting total prime weight is at most $X^{o(1)}\sum_{j\le J}(n^2+j)$ over every source and pair of widths, with the same bound for a prescribed schedule. A zero cardinality makes (1) immediate. The number of primes in a dyad is of order $X/\log X$. Markov's inequality thus gives (1) outside $o(X/\log X)$ primes with an $X^{o(1)}$ allowance chosen to absorb both the catalogue and polynomial factors in $n$. It suffices to impose (1) on dyadic $J$ and use monotonicity, since doubling an initial interval increases its weight by a bounded factor. For a prescribed schedule group the prefixes by dyadic **weight** and take the longest prefix in each occupied group. There are $O(\log X)$ groups and passing to one increases a prefix's weight by at most two. This proves the uniform assertion.

At $J\le p^{1/6}$ the right side of (1) is at most $p^{s s_{\rm nr}+1/3-1+o(1)}<1$ when $Y<2^{s_{\rm nr}n}$. The integral count is consequently zero, proving the first test.

## Fair-word growth at remote lags

Here the only source assumption is the square-root catalogue. At a nonreciprocal nontorsion source Smyth's theorem gives $H\ge\log\theta>1/4$, where $\theta^3=1+\theta$ and $\theta>1$. For nonzero signed words $u=U(\alpha)$ and $v=V(\alpha)$ of widths at most $n$, their quotient has absolute logarithmic height

~~~math
          h(u/v)\le(n-1)H/d+\log n .
~~~

Use the projective height of $[u:v]$. At each Archimedean embedding both coordinates have magnitude at most $n\max(1,|\alpha|)^{n-1}$, and at finite places both are integral. Hence $u=\alpha^j v$ would require $j\le n-1+(d/H)\log n<n+4n\log n$. At a reciprocal source the center identity already rules out these remote lags. [Smyth's nonreciprocal measure bound](https://doi.org/10.1112/blms/3.2.169)

There are at most $3^{\lceil b/2\rceil+\lceil b'/2\rceil}$ choices for the two signed symmetric words. For all widths with $b+b'\le4n/5$ this is $O(3^{2n/5})$. For $j\le(2X)^{1/6}$ the sum of the log-norm allowances $n^2+j$ is $X^{1/3+o(1)}$. The total exceptional log weight across the catalogue and all pairs of widths is at most $X^{(2/5)\log_2 3+1/3+o(1)}=o(X)$. Nonzero reductions guarantee nonzero native words. Thus any surviving hit contradicts the square-root inverse. When $b+b'\le n/2$ the number of pairs drops to $O(3^{n/4})$, and the sum of the same allowances for powers of two through $(2X)^{3/5}$ is $X^{3/5+o(1)}$. Now $(\log_2 3)/4+3/5<1$. Removing these exceptional primes proves the second test.

## All lags at orders below the two-thirds power

Fix $0<\rho<2/3$. Put $r=\operatorname{ord}_p(x)$ and assume $n\le r\le p^\rho$. Suppose $b,b'\le\lfloor n/2\rfloor$ and there is a hit at **any** lag $j$ modulo $r$ for which

~~~math
              \operatorname{ord}_p(x^{2j-b+b'})>\lceil\sqrt r\rceil .
~~~

For every fixed $0<\delta<\min\{s_{\rm nr},(1-3\rho/2)/s\}$ one then has $Y>p^\delta$ at all sufficiently large primes on a density-one set. This criterion concerns the position of the ratio anywhere in the subgroup. For example, at $r\le p^{3/5}$ any such hit gives every exponent $\delta<1/(10\log_2 3)$.

Indeed, take $Q=\lceil\sqrt r\rceil$. Pigeonholing the $(Q+1)^2>r$ residues $x^{a+jc}$ with $0\le a,c\le Q$ yields integers $q,d_0$ with $1\le q\le Q$, $|d_0|\le Q$ and $qj\equiv d_0\bmod r$. For large $r$ the difference $q$ between the $c$ coordinates is nonzero since $Q<r$, and signs can be chosen to make it positive. The order hypothesis implies $2d_0\ne q(b-b')$.

If $u,v$ are native nonzero differences of the indicated widths, $u^q=\alpha^{d_0}v^q$ would force $2d_0=q(b-b')$ by reversal. For negative $d_0$ clear the monomial denominator. On the dyad, each resulting nonzero norm has logarithm $O(n^2 (2X)^{\rho/2})$, from the degree $\le qn+|d_0|$, one-norm $\le2n^q$ and bounded source measure. There are $O(X^\rho)$ integer vector choices. At a reciprocal source with native support $Y\le p^\delta$, the number of word pairs through each pair of widths is $O(X^{s\delta})$. One may retain all catalogue sources of native support at most $(2X)^\delta$ for this count. Thus the total exceptional log weight is $X^{s\delta+3\rho/2+o(1)}=o(X)$. This proves the claim since such a mark has an exact reciprocal source.

A two-site consequence needs only subgroup membership. Fix $\rho>0$ and $\lambda\ge0$ with $3\rho/2+2\lambda<1$. If $n\le r\le p^\rho$ and

~~~math
               1+x^k\in\langle x\rangle
                 \quad\hbox{or}\quad 1-x^k\in\langle x\rangle
                  \qquad (1\le k\le p^\lambda),
~~~

then $Y\ge\theta^n$ on a density-one set for all sufficiently large primes, where $\theta^3=\theta+1$ and $\theta>1$. Both signs and the full range of positions are tested simultaneously. For instance at $r\le p^{3/5}$ all $k\le p^{0.049}$ qualify. The equality need only hold at some unspecified exponent of the subgroup.

For this consequence stop the native binary supports at the threshold $\theta^n$; the same proof applies since $2\log_2\theta<1$. At every retained mark with $Y<\theta^n$ there is a nontorsion source with exactly $Y$ native endpoints. For every $k\ge1$ the two native elements $\alpha$ and $1\pm\alpha^k$ are multiplicatively independent at such a source. Otherwise the sharp native two-site theorem would give at least $\theta^n$ endpoints. If the modular binomial lies in the subgroup, pigeonholing the two powers as above gives a nonzero relation vector with coordinates bounded by $\lceil\sqrt r\rceil$. Clearing its denominators gives a nonzero integral norm whose logarithm is $O(n^2 X^{\rho/2+\lambda})$ by the binomial coefficient sum and the degree bound. Counting $O(X^\rho)$ vectors and $O(X^\lambda)$ indices costs $X^{3\rho/2+2\lambda+o(1)}=o(X)$ in exceptional log weight. This excludes the hit at a slow source. The native bound and the earlier prime-field estimate with the individual relation exponents specified are in the [signed two-site theorem](../2026-12-11/the-plastic-lower-bound-at-every-signed-two-site-multiplicative-relation.md).
