# The sharp break count for dyadic runs with many primitive partitions

Let $`p`$ be prime, $`n=\lfloor\log_2p\rfloor`$, and $`K`$ the number of ordinary subset sums of an ordered list of $`n`$ nonzero sites in $`\mathbb F_p`$. Put $`h=(\ln K)/n`$. A break is a transition whose ratio differs from $`2`$. A signed word assigns $`+1`$ or $`-1`$ to a subset of the sites. A primitive part of the word is a nonempty zero subsum with no proper nonempty zero subsum. Write $`Z(W)`$ for the number of unordered partitions of the occupied sites into primitive parts.

A list with $`k-1`$ breaks always has $`kh\ge\ln2`$. In fact its longest dyadic run has length at least $`\lceil n/k\rceil`$, and the binary sums of any one run are distinct at this width. The constant $`\ln2`$ can be attained asymptotically even when every signed return has large size and one word has many primitive partitions.

Specifically, take $`k=\lfloor n^{1/3}\rfloor`$ and $`G=\lceil(\ln n)^2\rceil`$. For every sufficiently large prime there is a list $`A`$ with exactly $`k-1`$ breaks, $`|AA|<4n`$, and

```math
 kh=\ln2+o(1),\qquad
 \min_{\text{nonempty signed returns}}|\mathop{\mathrm{supp}}|>G.
```

Some signed word $`W`$ occupies at least $`n(1-h/\ln2)`$ sites and satisfies

```math
 \liminf_{p\to\infty}h\,Z(W)^{1/n}
 \ \ge\ 0.0465025\ldots\ >\frac1{22}.
```

The decimal denotes the constant in the [finite counting inequality](a-constant-factor-bound-for-primitive-partitions-of-a-power-word.md). In particular $`Z(W)\ge(1/(22h))^n`$ for all sufficiently large primes. The common multiplier and every ratio between distinct sites can simultaneously have multiplicative order greater than $`p^{1/3}`$ on a set of relative natural density one among the primes. The usual logarithmic width and the fixed common ratio $`2`$ hold throughout. [Related construction with Gaussian generators](../2026-12-09/how-few-breaks-in-a-power-list-permit-subexponential-prime-subset-sums.md)

## Choosing one odd multiplier to exclude small returns

Fix arbitrary $`k,G\ge2`$. We will choose an odd integer $`t>1`$ such that the infinite strip of positive integers

```math
 \{\,2^a t^i: a\ge0,\ 0\le i\lt k\,\}
```

has no signed return on at most $`G`$ distinct sites. Take $`\ell=\lceil\log_2(2kG)\rceil`$, $`Q=2^{40G\ell}`$, and let $`t`$ range over the odd integers in $`[Q,2Q)`$. All the sites are distinct by their valuations at $`2`$.

Any signed return contains a primitive one. Consider such a primitive return of size $`s\le G`$. In increasing order let its dyadic exponents be $`e_1,\ldots,e_s`$. Across any gap $`e_{j+1}-e_j>\log_2(G(2Q)^k)`$, the sum of the first $`j`$ signed terms has absolute value less than $`2^{e_{j+1}}`$. The remaining terms are multiples of $`2^{e_{j+1}}`$. Thus the first $`j`$ terms sum to zero, contrary to primitivity. Subtracting $`e_1`$ from every exponent therefore leaves a pattern with all exponents in $`[0,M]`$, where

```math
 M=G\lceil\log_2(2G(2Q)^k)\rceil,\qquad M+1\le44kG^2\ell.
```

Each pattern on distinct pairs $`(a,i)`$ specifies a polynomial in the candidate multiplier $`t`$ of degree less than $`k`$. In every occupied row its coefficient is a signed sum of distinct powers of two, hence is nonzero. Thus the polynomial vanishes at fewer than $`k`$ candidates. There are at most $`G[2k(M+1)]^G`$ ordered sign and site patterns. Since $`2k(M+1)\le88k^2G^2\ell\le2^{6\ell}`$, the fraction of odd candidates prohibited is bounded by

```math
 \frac{2kG[2k(M+1)]^G}{Q}
 \le 2^{\ell+6G\ell-40G\ell}<1.
```

Take the least surviving odd $`t`$. This specifies a single integer for all row lengths at the chosen $`k,G`$, with $`\ln t=O(G\ln(kG))`$.

## Exact subset count and transfer to the prime

Use $`k`$ rows of lengths $`d_i\in\{\lfloor n/k\rfloor,\lceil n/k\rceil\}`$, choosing the longer rows first. Row $`i`$, for $`0\le i<k`$, lists $`t^i,2t^i,\ldots,2^{d_i-1}t^i`$ in that order. Its binary sums are exactly $`t^i`$ times the integers in $`[0,2^{d_i}-1]`$. If $`2^{\lfloor n/k\rfloor}\ge t`$, the first $`i`$ rows already contain all base-$`t`$ expansions of length $`i`$. Inducting on $`i`$, their subset sums fill an interval reaching at least $`t^i-1`$, so the translates contributed by the next digit abut or overlap. The full sumset is exactly $`[0,S]`$ in the integers, with

```math
 S=\sum_{i=0}^{k-1} t^i(2^{d_i}-1)
   < k t^{k-1}2^{\lceil n/k\rceil}.
```

For $`k=\lfloor n^{1/3}\rfloor`$ and $`G=\lceil(\ln n)^2\rceil`$, we have $`k\ln t=O(n^{1/3}(\ln n)^3)=o(n/k)`$. In particular the digit condition holds, $`2S<p`$ for large $`n`$, and every equality of binary sums modulo $`p`$ holds in the integers. This preserves every signed return and the primitivity of every part. The $`k-1`$ row boundaries are genuine breaks since their transition ratios equal $`t/2^{d_i-1}`$ and $`t\ne2^{d_i}`$ both over the integers and after reduction. Also

```math
 K=S+1,\qquad
 \lceil n/k\rceil\ln2\le \ln K
 \le\lceil n/k\rceil\ln2+(k-1)\ln t+\ln(2k).
```

Now $`kh\to\ln2`$. With $`m=\lfloor n/k\rfloor\ge k`$, products of sites use at most $`2m+1`$ dyadic exponents and $`2k-1`$ exponents of $`t`$. Thus $`|AA|\le(2m+1)(2k-1)<4n`$. Finally $`G/\ln(1/h)\to\infty`$. Applying the finite counting inequality for abelian lists yields the stated occupancy and partition count. The same proof permits any $`k,G\to\infty`$ with $`G/\ln k\to\infty`$ and $`kG\ln(kG)=o(n/k)`$. [Finite counting inequality and its constant](a-constant-factor-bound-for-primitive-partitions-of-a-power-word.md)

If small multiplicative doubling is dispensable, independent odd row offsets improve the permissible parameter range. Take $`z_i`$ independently uniform among the odd integers in $`[Q,2Q)`$ and use rows $`2^a z_i`$. The exponent-gap proof applies to a minimal relation of distinct indexed sites, with $`2Q`$ in place of $`(2Q)^k`$. Each pattern specifies a nonzero linear equation in the offsets, with a nonzero coefficient in every occupied row. Conditioning on all but one occupied offset bounds its probability by $`2/Q`$. The preceding union bound yields a choice excluding all the patterns, including repeated sites, which would give a return of size two. Since the total sum is less than $`2Qk2^{\lceil n/k\rceil}`$, the same sharp bound and partition conclusion now only need $`G\ln(kG)=o(n/k)`$ and $`G/\ln k\to\infty`$.

## Multiplicative orders

In the rank-two construction $`t`$ depends only on the width. For $`2^n\le p<2^{n+1}`$, all nontrivial ratios belong to the same set of $`O(n)`$ positive rational numbers $`2^e t^j\ne1`$. Their reduced numerators and denominators have $`O(n)`$ binary digits. If a ratio $`u/v`$ has order at most $`p^{1/3}`$, the prime divides the nonzero integer $`u^r-v^r`$ for some $`r\le 2^{(n+1)/3}`$. Taking the product of the absolute values over all these $`r`$ and ratios gives a logarithm of order $`O(n^2 2^{2n/3})`$. There are at most $`O(n 2^{2n/3})`$ exceptional primes in that dyadic interval. Summing over intervals and using the prime number theorem gives relative natural density zero among the primes. If individual sites must also have order greater than $`p^{1/3}`$, multiply all sites by a common nonzero scalar. There are $`O(p^{2/3})`$ elements of smaller or equal order, by summing over the roots of $`x^r=1`$. Fewer than $`p-1`$ scalars are excluded by the $`n`$ sites at large $`p`$. Scaling preserves all signed returns and multiplicative ratios.

## Bounds when every part must fit inside a short interval

Write $`B=k-1`$. For any $`n`$-site prime list with $`B`$ breaks from ratio $`2`$ at this width, every signed return crosses a break. Any part spanning at most $`f`$ consecutive positions and crossing a given break lies among the $`2(f-1)`$ positions adjacent to it. Consequently a word admitting a partition of span at most $`f`$ occupies at most $`2B(f-1)`$ sites.

There is also a bound valid for arbitrary lists. Suppose the minimum signed return has size at least $`g\ge2`$, and write $`Z_f(W)`$ for the count restricted to parts of span at most $`f`$. Mark the least occupied position of each part as its leader. There are at most $`\lfloor n/g\rfloor`$ leaders, so there are at most $`\exp(nH_2(1/g))`$ possible leader sets, where $`H_2(x)=-x\ln x-(1-x)\ln(1-x)`$. Once the set is fixed, every occupied nonleader chooses a leader from its preceding $`f`$ positions. Write $`c_j`$ for the number of leaders in that window at position $`j`$. Assignments number at most $`\prod_{j=1}^n(1+c_j)`$. Each leader belongs to at most $`f`$ windows. The arithmetic-geometric mean inequality gives

```math
 Z_f(W)^{1/n}\ \le\ e^{H_2(1/g)}(1+f/g).
```

Thus $`Z_f(W)\ge (1/(22h))^n`$ with $`g\to\infty`$ and $`h\to0`$ requires $`f\ge (1/22-o(1))g/h`$. If such a word occupies $`(1-o(1))n`$ sites in dyadic runs with $`Bh\to\ln2`$, combining the two restrictions gives

```math
 f^2\ \ge\ \left(\frac1{44\ln2}-o(1)\right)ng.
```

In particular a cap $`f=o(\sqrt{ng})`$ rules out the full count and occupancy together in this sharp dyadic regime. The constructed partitions above have unrestricted span. In the finite cyclic formulation of Lehmer's conjecture every transition in the original list has its own prescribed ratio $`y`$. The span argument here uses the dissociation of dyadic runs. [Finite cyclic formulation](https://arxiv.org/abs/1810.13363)
