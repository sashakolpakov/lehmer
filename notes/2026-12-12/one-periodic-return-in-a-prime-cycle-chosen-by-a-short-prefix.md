# One periodic return in a prime cycle chosen by a short prefix

A single fair binary word selects a multiplier in a prime field, a periodic target and the random subset sum to compare with it. At most one multiplier is used for the comparison. The success exponent is exactly the infimum of the native binary min-entropy rates. This gives a finite cyclic-group test for Lehmer with a fixed distribution for the prefix length, of mean two at every width before truncation.

Choose independently a uniform $m$-bit prime $p$ and a uniform word of $m$ bits. Read from increasing powers starting at zero whenever a new block is evaluated.

1. Let $k$ be the one-based position of the first one. After that bit, read two blocks $A,B$ of $k$ bits each, then $r=\lceil\log_2 k\rceil$ selector bits. Fail if the bits do not fit with at least one tail bit, or if $A=B$.
2. List in increasing order of least positive representative all $x\in\mathbb F_p^\times$ of order greater than $m^{4/3}$ with $A(x)=B(x)$. The selector gives a zero-based index uniformly distributed in $[0,2^r)$. Fail if the list has no entry at that index.
3. Let $C$ be the remaining $n=m-3k-r$ bits. At the selected $x$, test whether $C(x)$ equals the evaluation of the length-$`n`$ truncation of $AAAA\ldots$.

Write $q_m$ for the success probability. For a nontorsion algebraic unit $\alpha$ let $b_j(\alpha)$ be the greatest probability of any one endpoint of a fair $j$-bit sum at $\alpha$. Define

```math
 h_\infty(\alpha)=\lim_{j\to\infty}-\frac{\log b_j(\alpha)}j,
 \qquad g=\inf_\alpha h_\infty(\alpha).
```

Concatenating modal blocks gives $b_{j+l}\ge b_j b_l$, so the limit exists and is the infimum of the finite-width exponents. The test satisfies

```math
                   \lim_{m\to\infty}-\frac1m\log q_m=g .
```

In particular Lehmer's conjecture is equivalent to $q_m\le e^{-cm}$ for some fixed $c>0$ and all sufficiently large $m$. Indeed for $H=\log M(\alpha)$ one has $I(H)\le h_\infty(\alpha)\le H$. The lower bound comes from the maximum-atom estimate, with $I$ increasing and positive on the positive half-line. The upper bound comes from at most $e^{jH+O_\alpha(\log(2j))}$ possible native endpoints. The known degree-ten unit gives $g\le\log(1.18)<(\log2)/3$. [Native bounds and the previous three-word test](three-ordinary-subset-sums-at-one-random-prime.md#three-estimates-for-the-probability)

The root list has at most $k-1$ entries since $A-B$ is nonzero modulo every prime. The untruncated law is $\Pr(k=j)=2^{-j}$, hence the expected number of candidates per trial is at most one. The selector keeps the weight of each candidate between $1/(2k)$ and $1/k$. One can split the linear-factor part of $A-B$ over $\mathbb F_p$ and check the order cutoff by testing powers through $\lfloor m^{4/3}\rfloor$.

## Bounds uniform over the short blocks

First expose $k,A,B$. Put $D=A-B$ with its initial monomial removed and its leading sign normalized. At every eligible root its integral factor responsible for the root is nontorsion for sufficiently large $m$. In fact cyclotomic factors have degree below $m$, their indices are prime to $p$, and the totient of any eligible order exceeds $m$. The remaining bits are independent of $p,A,B$ and the selector. Let $V$ be their signed difference from the periodic target.

For an integral nontorsion irreducible $F\mid D$ one has $\Pr(F\mid V)\le e^{-ng}$, whatever target was prescribed. There are at most $k$ factors. For fixed words the total number of accidental scalar root incidences is bounded by charging $\log p$ to each root shared by $F\bmod p$ and $V\bmod p$ with $F\nmid V$. The sum of the charges over all primes and all these $F$ is bounded by

```math
               k\log(2m)+\tfrac12 m\log(2k).
```

Indeed each individual nonzero resultant is bounded by $m^{\deg F}M(F)^{m-1}$. The sum of factor degrees is at most $k-1$ and their measures multiply to at most $M(D)\le\sqrt k$. A shared scalar root contributes to the nullity of the determinant defining the resultant modulo $p$. The zero polynomial $V$ contributes no accidental hits. This bound permits the selector to depend on the list of roots at the sampled prime. [Detailed resultant argument](how-many-alternative-words-a-single-integral-factor-of-the-first-collision-explains.md)

Consequently the prime-averaged accidental probability is $O(m\log(2m)2^{-m})$ by the prime number theorem. For the native contribution it suffices to bound

```math
  \sum_{k\ge1}2^{-k} k\, e^{-(m-3k-r)g}
       \le C_g e^{-mg}.
```

The series for $C_g$ converges because $3g<\log2$ and $e^{rg}$ grows at most polynomially in $k$. Invalid prefix lengths were added only in this upper bound. This proves the lower bound on the decay exponent without a count of all small-measure polynomials.

For the reverse inequality fix a source with $h_\infty(\alpha)<\log2$ and choose $k$ large and fixed. Its largest native $k$-block class has size $2^k b_k(\alpha)>1$ for every sufficiently large $k$. Prescribe two distinct strings from that class as $A,B$. This has joint probability $2^{-3k}$ including the prefix-length choice. A positive fraction of all primes in the dyad admit an eligible reduction of the minimal polynomial of $\alpha$. Indeed the fixed-field prime ideal theorem counts the degree-one roots, and roots of order at most $m^{4/3}$ have total log weight $O_\alpha(m^{8/3})$ by the norms of $\alpha^j-1$. At such primes a selector hits a root of the source with probability at least $2^{-r}$. Independently, the probability that every complete $k$-block of the tail hits the chosen native class and its last partial block equals the corresponding prefix of $A$ is at least

```math
                       b_k(\alpha)^{\lfloor n/k\rfloor}\,2^{-k}.
```

This event gives the required match. First take the width limit, then take $k$ large and the infimum over fixed sources. This proves the claimed rate. [Fixed-source root count](three-ordinary-subset-sums-at-one-random-prime.md#three-estimates-for-the-probability)

## Each fixed prefix has its own positive rate

Fix distinct $A,B$ of length $k$. For each nontorsion irreducible $F\mid A-B$, let $c_j$ be the native probability of matching the periodic target at width $j$. The sequence $c_{lk}$ is supermultiplicative in $l$. For $0<j<k$, forcing the missing bits gives $c_{lk+j}\ge 2^{-j}c_{lk}$ and $c_{(l+1)k}\ge2^{-(k-j)}c_{lk+j}$. Thus $h(F;A,k)=\lim_j-j^{-1}\log c_j$ exists. At complete blocks both $A$ and $B$ realize the target, so

```math
       0\lt I(\log M(F))\le h(F;A,k)\le (1-1/k)\log2 .
```

Given this fixed prefix length and the two blocks, but before choosing the prime and selector, the exact success exponent is the minimum of $h(F;A,k)$ over its nontorsion factors. The root-count lower bound applies separately to every such factor. The native union and accidental prime estimate give the reverse bound. If there is no such factor the prefix has no eligible root at large widths.

If $g=0$, the seed length under the law conditioned on success tends to infinity in probability. Each fixed finite list of prefixes has a positive decay exponent or gives no successes. At the same time $k/m\to0$ conditionally in probability, since $\Pr(k>\delta m)\le 2^{-\lfloor\delta m\rfloor}$ for fixed $\delta>0$ and the total success probability has rate zero. Thus the fixed seed distribution can put almost all its unconditioned mass at very short lengths and still detect a vanishing gap through larger lengths.

## Simultaneous comparison for every input word

One may keep the same test and choose primes in $[P,2P)$ with $P=2^m m^{1+\epsilon}$ for any fixed $\epsilon>0$. The preceding rate proof still applies. In addition, outside $O(m^{-\epsilon})$ of these primes, **every input word of length $m$ simultaneously** has the following property. If a selected root passes the long-word test, it reduces a common integral nontorsion factor of $D$ and $V$. The same statement covers every candidate root, regardless of the selector.

To see this, sum the root-charge bound above over all $2^m$ input words. In the untruncated prefix law $\mathbb E k=2$ and $\mathbb E\log(2k)=O(1)$, so the total charge is $O(2^m m)$. Dividing by the log weight of a prime and by the number of primes in the dyad gives $O(2^m m/P)$. A common integral factor accounts for all its modular roots automatically. The longer prime uses only $O_\epsilon(\log m)$ additional bits. This uniform removal of accidental roots leaves the individual positive prefix rates above. A common positive lower bound across all prefixes remains open.

## A finite prime example

At width $19$ take $p=262151$, first-one position $k=3$, $A=110$, and $B=001$, with each block written from lowest to highest exponent. The two roots of $T^2-T-1$ in increasing order are $44926$ and $217226$, of orders $131075$ and $262150$. The periodic target on the remaining eight bits is $11011011$. Its value in the native quadratic ring is $17+27\alpha$. At either root the four matching tails are $00100111$, $00111011$, $11000111$ and $11011011$. Since two of four possible selectors choose a root, the conditional success probability given these two blocks and $k$ is $1/128$. Exhaustive evaluation of the entire test at this prime gave $728$ successful input words out of $524288$, with $32$, $168$ and $528$ from first-one positions three, four and five respectively. Independent summation over valid selectors and their matching tails gives the same total.
