# Why two partitions can account for the full count on a general prime list

At every sufficiently large prime $`p`$, put $`n=\lfloor\log_2 p\rfloor`$. There is a list of $`n`$ distinct nonzero elements of $`\mathbb F_p`$, each of multiplicative order greater than $`p^{1/3}`$, with the following properties. Let $`K`$ count its binary subset sums and put $`h=(\ln K)/n`$ and $`D=\ln(1/h)`$. Here $`h\to0`$. There is a signed word $`W`$ on $`n-O((\ln n)^{2/3})`$ sites and a cap $`J`$ such that

```math
 \begin{split}
 &\min\{\text{size of a nonempty signed return on the list}\}=2t,
 \qquad t=\lceil(\ln n)^{2/3}\rceil,
 \\ &D\sim\tfrac12(\ln n)^{1/3},\qquad J/t\longrightarrow\infty,
 \\ &\frac1n\ln\#\{\text{primitive partitions of }W\text{ with part sizes at most }J\}
          =D-o(1).
 \end{split}
```

A part uses the signs prescribed by $`W`$ and is primitive when no proper nonempty subword of that part sums to zero. The displayed partitions are unordered. Every one consists of parts of size exactly $`2t`$. The rows of **two particular partitions** already span all their incidence vectors. On this span the minimum possible support of a $`j`$-dimensional subspace is exactly $`t(j+1)`$ at every admissible $`j`$. Thus even these support restrictions at every dimension allow $`(e^{-o(1)}/h)^n`$ primitive partitions on a general list. One version has the same ratio at all but a vanishing fraction of consecutive links. A fixed-template reordering permits a bounded number of exceptional links at arbitrarily large prime widths.

## A family of equal sums with private coordinates

Set $`k=\lfloor n/(2t)\rfloor`$. Make $`2k`$ disjoint bundles of $`t`$ sites and leave the remaining $`n-2kt`$ sites outside the bundles. Start over the integers with independent formal variables $`v,u_{i,j}`$ for $`1\le i\le 2k`$ and $`1\le j<t`$, and a further private variable for each outside site. The entries of bundle $`i`$ are

```math
        u_{i,1},\ldots,u_{i,t-1},\quad v-\sum_{j=1}^{t-1}u_{i,j}.
```

Give every site in the first $`k`$ bundles a plus sign and every site in the next $`k`$ a minus sign. These are the positive bundles $`A_i`$ and negative bundles $`B_i`$, respectively. Omit the outside sites from $`W`$. A linear identity among the entries must assign the same coefficient to every site of each bundle. This follows by comparing each private coefficient with that of its last site. Every outside-site coefficient must vanish, and comparing the coefficient of $`v`$ says that the bundle coefficients sum to zero. In particular the least nonzero signed identity has $`2t`$ sites. For subwords of $`W`$ the primitive formal identities are exactly $`A_i\cup B_j`$.

## One projection preserves every short identity

Put $`Q=n k^{-1/(2t)}`$. Choose a prime $`q`$ in $`[e^Q,3e^Q]`$, possible by Bertrand's postulate for large $`n`$. Assign to every formal variable, including $`v`$, an independent uniform integer in $`[0,q-1]`$. Use these ordinary integers in the bundle formula, before reducing the resulting list modulo $`p`$. Set

```math
                        J=\left\lfloor\frac{\ln q}{3\ln(2n)}\right\rfloor .
```

Here $`Q=n^{1-o(1)}=o(n)`$, $`J\gg t`$ with $`J/t\to\infty`$, and every signed sum has absolute value at most $`ntq=o(p)`$. Thus vanishing modulo $`p`$ forces integer vanishing and then vanishing modulo $`q`$. A nonformal signed word of size at most $`J`$ gives a nonzero linear form over $`\mathbb F_q`$. Indeed each private coefficient has absolute value at most two and the coefficient of $`v`$ has absolute value at most $`J<q`$. This form vanishes with probability $`1/q`$. Taking a union over all such words costs at most $`(2n)^{J+1}/q=o(1)`$. Every short signed identity is therefore formal with probability tending to one, simultaneously over all sites and signs. This also ensures distinct nonzero entries.

The $`m=2k(t-1)`$ private sites $`u_{i,j}`$ alone have every residue modulo $`q`$ as a subset sum with probability tending to one. The $`2^m-1`$ readings of nonempty subsets are pairwise independent and uniform modulo $`q`$ because different nonzero binary incidence vectors are linearly independent in pairs. Chebyshev's inequality and a union bound give probability at most $`q^2/(2^m-1)=o(1)`$ of missing any residue. Since $`2ntq<p`$ for large $`n`$, distinct integer sums remain distinct modulo $`p`$. On this same event,

```math
                         q\le K\le 2ntq+1,
 \qquad D=\frac{\ln k}{2t}+o(1).
```

One may also require $`u_{1,2}^2\ne u_{1,1}u_{1,3}`$ modulo $`q`$. The forbidden event has probability at most $`2/q`$, and the nonzero determinant has absolute value below $`p`$. Choose an outcome meeting all requirements. Scale the entire list by one nonzero scalar modulo $`p`$. This preserves subset-sum cardinality, every signed identity, and the failure of the three-term geometric-progression identity. A uniform scalar sends each site to a uniform nonzero element. At most $`\sum_{r\le p^{1/3}}r=O(p^{2/3})`$ elements can have order at most $`p^{1/3}`$, so some scalar makes all the orders greater than $`p^{1/3}`$.

## The partitions and their joint row space

For the chosen list, every primitive part of $`W`$ of size at most $`J`$ is the union of one positive and one negative bundle. These pairs are primitive even over the prime because all their proper subwords have size below $`2t`$. Thus a partition subject to this cap is exactly a bijection between the two families of bundles. There are $`k!`$ choices. Stirling's formula and $`0\le n-2kt<2t`$ give

```math
 \frac{\ln(k!)}n=\frac{\ln k}{2t}-\frac1{2t}+O\!\left(\frac{\ln k}{n}\right)
                 =D-o(1).
```

Compare the identity matching with the cyclic matching that assigns $`B_{i+1}`$ to $`A_i`$, with indices taken cyclically. Their overlap graph has one vertex for each part on each side and one edge for each occupied site joining its two parts. It is a cycle on $`2k`$ vertices with each link replaced by $`t`$ parallel edges. Orient the edges from left to right. The rows of the vertex-edge incidence matrix are the partition rows up to signs on the right vertices. The graph is connected, so their rank is $`2k-1`$. Multiplying each coordinate by its sign in $`W`$ gives the corresponding space of signed returns.

Explicitly the untwisted span consists of vectors constant on each of the $`2k`$ bundles, whose $`k`$ positive-bundle coordinates sum to the sum of the $`k`$ negative-bundle coordinates. Every matching row belongs to it. This one-equation code on the bundles has dimension $`w-1`$ when restricted to any $`w\ge1`$ bundles with all other coordinates zero. A $`j`$-dimensional subspace has support on at least $`j+1`$ bundles and this bound is attained. Each bundle has $`t`$ sites, proving the full hierarchy $`t(j+1)`$ for $`1\le j\le2k-1`$. These row-space facts hold over the rationals and over $`\mathbb F_p`$.

## The same ratio at almost every adjacent step

The preceding construction can retain ratio two inside almost every link at the original width. Use a single private variable $`u_i`$ per bundle and give its $`t`$ sites the values

```math
    u_i,\ 2u_i,\ \ldots,\ 2^{t-2}u_i,\quad v-(2^{t-1}-1)u_i .
```

All formal **signed** identities are still exactly the whole-bundle identities. If the last coefficient is a sign, all other coefficients minus that sign are of the same weak sign. Their binary weighted sum can vanish only if they all vanish. If the last coefficient is zero, distinct powers of two have no nontrivial signed zero sum. The formal coefficient at $`v`$ gives the same remaining equation as before. The $`u_i`$ coefficients have absolute value at most $`2^t<q`$, and the whole list has signed sum range contained in $`[-n2^tq,n2^tq]`$. Its logarithmic range overhead above $`\ln q`$ is $`O(t+\ln n)`$, giving the same additive estimate for $`D`$. The $`2k`$ private first sites already cover the residues modulo $`q`$ with high probability. Indeed $`\ln q/(2k)\sim t k^{-1/(2t)}\to0`$ for this choice of $`t`$. The same two projection estimates prove every conclusion about signed returns, counts and row ranks. Require also $`v\ne(2^t-1)u_1`$ modulo $`q`$, at a further probability cost $`1/q`$. This prevents the last site of the first bundle from continuing its progression, including after reduction to $`p`$ and common rescaling.

Only the two links at the end of each bundle and the $`O(t)`$ links involving the suffix can depart from ratio two. Their number is $`O(n/t)`$. On a set of primes of relative density one this common ratio has multiplicative order greater than $`p^{1/3}`$. In a dyad $`[X,2X]`$ every exceptional prime divides some $`2^j-1`$ with $`j\le(2X)^{1/3}`$. Their product has logarithm $`O(X^{2/3})`$, giving $`O(X^{2/3}/\ln X)`$ exceptions. The size bound here uses signed returns on distinct sites. The identities $`2u_i-(2u_i)=0`$ using a coefficient two on the first site explain the distinction from arbitrary integer coefficient cost.

One can retain a growing minimum **integer coefficient cost** as well by using an integer ratio $`r=2J+1`$ in place of two. Complete each bundle with $`v-(1+r+\cdots+r^{t-2})u_i`$. At cost at most $`J`$ every difference of two site coefficients has magnitude less than $`r`$. If the $`u_i`$ coefficient vanishes as an integer, repeated reduction modulo $`r`$ forces all these differences to vanish. Its absolute size before reduction to $`q`$ is at most $`2Jr^t<q`$ eventually since $`t\ln r=O((\ln n)^{5/3})=o(Q)`$. The estimate $`(2n)^{J+1}`$ also counts all words of coefficient cost at most $`J`$ by listing signed sites with repetitions. The logarithmic range overhead is now $`O(t\ln r+\ln n)=o(Q/t)`$, so the same rate and least cost $`2t`$ hold. Choose $`q`$, and hence $`r`$, deterministically for each width. The dyadic order sieve for the common ratio works on each interval $`[2^n,2^{n+1})`$ with the extra factor $`\ln r=O(\ln n)`$ in the exceptional count. It still gives relative prime density one.

## A common ratio at the scale of a fixed template

Fix one sufficiently large integer template constructed above, before its common modular rescaling, and keep just its $`N=2kt`$ bundle sites. The coverage argument already used only the private bundle sites, so its integer binary support still has $`q\le K_0\le2ntq+1`$. Let $`M`$ be the sum of the absolute values of its entries. Choose the integer radix $`R=2M+1`$. On an arbitrarily long list, repeat that template on consecutive blocks, multiplying the entries of block number $`a`$ by $`R^a`$, with block numbers starting at zero. Thus $`z_{i+N}=Rz_i`$ for every valid $`i`$.

Every signed integer return splits into signed integer returns on each block. Indeed a block contributes a digit in $`[-M,M]`$, and a zero radix sum first forces its least digit to vanish modulo $`R`$, hence to vanish as an integer. Iterate after division by $`R`$. Distinct sequences of binary block readings also give distinct integer endpoints by applying this argument to their differences. On the natural width $`n'=\lfloor\log_2p'\rfloor`$ at any sufficiently large prime $`p'`$, every signed sum has absolute value at most $`O_R(R^{n'/N})<p'`$, since $`\ln R/N=o(1)`$ as the starting templates grow. Take the starting template large enough that $`\ln R/N<\ln2`$. The integer conclusions therefore transfer to every subsequent sufficiently large prime. All sites are again distinct and nonzero by the splitting rule and the original bound through size two. A common scaling modulo $`p'`$ gives the same high individual orders as above, retaining the common ratio over a full block.

Use $`W`$ on every complete block and omit the final partial block. There are exactly $`(k!)^{\lfloor n'/N\rfloor}`$ primitive partitions through size $`J`$, all in the span of the same two matchings repeated blockwise. Each part now has span at most the fixed $`N`$. For any prescribed $`f(n')\to\infty`$, this span is at most $`f(n')`$ eventually at each fixed template. The support rate satisfies $`\ln K_{n'}/n'\to\ln K_0/N`$ by the radix product of supports. Consequently the difference between the partition count per site in logarithmic scale and $`\ln(N/\ln K_0)`$ tends to zero as the starting templates grow, taking the subsequent prime width to infinity first. In the private-coordinate construction the failure of geometric progression at three adjacent private sites persists at all sufficiently large primes. In the ratio-two version the first bundle still fails the progression at its last site. Additional arithmetic control specific to consecutive powers of a *single* multiplier is needed to exclude this construction.

## Long runs with a bounded number of breaks

The same multiset in the radix extension admits a different ordering. At width $`n'=aN+v`$, $`0\le v<N`$, site type $`i`$ appears as $`z_iR^j`$ for $`0\le j<d_i`$, where $`d_i=a+1`$ for the first $`v`$ types and $`a`$ for all others. Read these $`N`$ complete runs in succession, one run per type. At most $`N-1`$ adjacent links can then differ from the **same** ratio $`R`$ independently of $`n'`$. Neither permutation nor scaling changes the returns or their cardinalities. The two partitions and their row space are taken in the permuted site coordinates. The pieces in one complete level $`j`$ can now span a positive fraction of the full list. The bounded-break assertion does not require a cap on their span. At each fixed stage, $`R>1`$ is a fixed integer, so the product sieve using $`R^j-1`$ ensures $`\mathrm{ord}_{p'}(R)>p'^{1/3}`$ on a density-one set of the subsequent primes. All individual sites can still have that order bound after common scaling.

For a simultaneous cap on spans, fix any $`f(n')\to\infty`$ and put $`F=\min(f(n'),\sqrt{n'})`$. Group the $`a`$ complete levels into chunks of at most $`d=\lfloor F/N\rfloor`$ levels, with only the last chunk shorter, and take $`n'`$ large enough that $`d\ge1`$. Inside each chunk read by type, in increasing level order. Append the final partial level. Each complete level lies in an interval of at most $`Nd\le f(n')`$ sites. The number of links at which ratio $`R`$ can fail is at most $`N\lceil a/d\rceil+N=O(Nn'/F+N)`$. It is $`o(n')`$ as subsequent prime widths grow at the fixed stage. The earlier partition count through size $`J`$ and the additive rate are unchanged. Thus controlling only a fixed number of link errors without a span restriction, or a vanishing fraction of errors with an arbitrarily slowly growing span cap, still allows the full two-partition count. The number $`N-1`$ in the bounded-break construction depends on the template and grows across stages.

There is a direct limitation on a further reduction in the number of breaks. If an arbitrary nonzero list of width $`w`$ splits into $`B`$ runs of one common ratio $`x`$, the longest run has length $`l\ge w/B`$ and support cardinality $`K_l(x)`$. Hence $`K(\mathrm{list})\ge K_l(x)`$, and splitting the pure list into intervals of length at most $`l`$ gives $`K_w(x)\le K_l(x)^{\lceil w/l\rceil}\le K(\mathrm{list})^B`$. In particular, if the product of the number of runs with the broken list's support rate tends to zero, the pure power list of the same ratio and width already has vanishing support rate. The exact consecutive-power question remains open.
