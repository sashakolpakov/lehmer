# Testing ordinary subset sums at one arbitrarily slowly growing cardinality

Fix any integer schedule $t=t(n)\to\infty$ with $t=o(n)$. In $C_p$ put $n=\lceil\log_2p\rceil$. For $x\ne0$ and $G\ge1$ let $r_{n,t,G}(x)$ be the largest size of a set of exponent positions $J\subset[0,n)$ such that no element of $C_p$ has more than $G$ representations as the sum of exactly $t$ distinct powers from $J$. For $G=1$ this is the restricted $B_t$ property. A mask of size below $t$ satisfies the property vacuously. Such masks have vanishing relative size in this regime.

For each prime minimize $r_{n,t,G}(x)/n$ over multipliers of order at least $n$. Write $\rho(t,G)$ for the supremum of the real thresholds below which this minimum falls only at a set of primes of relative density zero. Let $b_m(\alpha)$ be the largest number of the first $m$ powers on which *all* binary sums are distinct. For a nontorsion algebraic unit put $b(\alpha)=\inf_m b_m(\alpha)/m$ and $h(\alpha)=\inf_m (\ln Y_m(\alpha))/m$, where $Y_m$ counts all binary endpoints. Both infima are limits by subadditivity. Put $`b_*=\inf_\alpha b(\alpha)`$ and $`h_*=\inf_\alpha h(\alpha)`$.

* If $G=G(n)\ge1$ and $\ln G=o(t)$, then $`\rho(t,G)=b_*`$ exactly.
* For any fixed $K\ge1$, one has $`b_*\le\rho(t,K^t)\le h_*/\ln(1+1/K)`$. In particular $\rho(t,K^t)>0$ is equivalent to Lehmer's conjecture.
* For bounded $t$ the threshold $\rho(t,1)$ is unconditionally positive, with a lower bound depending on the bound on $t$.

Thus one can prescribe a single subset size growing as slowly as desired and ask only for a positive-density set of positions on which the multiplicity bound holds. In particular, a proof with $G=1$ or with any fixed $K^t$ suffices. All sums in the test use ordinary subsets, with no prescribed signs or subfamily of special targets. These equivalences also hold under the order cutoff in Theorem 4(c) of the finite-field formulation, and more generally for every polynomially bounded cutoff $f(n)$ with $\liminf\ln f(n)/\ln n\ge1$. The assertions here about density concern the fraction of primes, with all eligible multipliers required at each retained prime. [Finite-field formulation](https://arxiv.org/pdf/1810.13363#page=3) · [Native binary rank versus Mahler measure](../../solved-conjectures/research/lehmer-mahler-measure/periodic-dissociated-powers-and-the-mahler-gap.md).

## All sparse equalities lift at the same mark

On $X=2^{n-1}<p<2X$, there are only $\exp(o(n))$ ternary polynomials of weight at most $2t$ on the first $n$ sites. Indeed sum $2^j\binom nj$ up to $2t=o(n)$. Remove monomial factors and choose the leading sign so each nonconstant polynomial is monic with unit constant. Across all pairs $F,G$ of these polynomials and all monic irreducible factors $P$ of $F$, discard prime divisors of every nonzero resultant of $P$ and $G$. Each nonzero resultant has log absolute value at most $2n\ln(2t)$ by the Mahler and coefficient norm estimates. The total prime cost is $X^{o(1)}$ per dyad.

At a remaining prime, if any such nonzero word vanishes at the chosen $x$, fix one, and fix a factor $P$ vanishing at $x$. Then *every* such word vanishing at $x$ is divisible by $P$. Conversely, every such word divisible by $P$ vanishes at $x$. At the eligible orders the shifted-prime divisor estimate removes a further set of relative density zero and ensures every marked factor is nontorsion. At order above $2n^2$ there is no additional prime loss. Thus all ordinary $t$-subset equalities at the mark coincide with those at a single nontorsion algebraic unit $\alpha$, or there are no collisions. A native dissociated mask of size $`b_n(\alpha)\ge nb_*`$ qualifies for every $G\ge1$. This proves the lower bounds. [Excluding marked cyclotomic factors at full width](the-order-cutoff-for-full-width-primitive-relation-counts.md#removing-all-cyclotomic-witnesses-near-the-binary-width).

## Erasing short signed relations from one cardinality layer

The following finite assertion works for any list in an abelian group. Suppose $|J|\ge2t$ and every size-$`t`$ target has multiplicity at most $G$ on $J$. Let $m,k\ge1$ satisfy
```math
                      km\le t,\qquad 2^k>G(km+1).
```
Deleting at most $(k-1)m$ sites from $J$ destroys every signed zero relation of weight at most $m$. Indeed, if $k$ such relations had pairwise disjoint supports, independently choosing the positive or the negative side of each would give $2^k$ distinct subsets of one union of at most $km$ sites, all with the same endpoint. Some cardinality $s\le km$ would occur more than $G$ times. One may pad all these subsets to cardinality $t$ by the same sites outside the union, since $|J|\ge2t$. This is a contradiction. A maximal family of disjoint short relations thus has fewer than $k$ members, and its union meets every short relation. This proof permits one side of a relation to be empty. The switches may have different supports, sizes and sign patterns.

For example, at $G=1$ and $t$ sufficiently large one may take $k=\lceil\log_2(t+2)\rceil$ and $m=\lfloor t/k\rfloor$. At a cost of at most $t$ sites this removes all signed relations up to weight $\lfloor t/k\rfloor$ anywhere in the retained list. For general $G$ choose $k=\lceil\log_2(G(t+1)+1)\rceil$ and the same $m$. If $\ln G=o(t)$ then $m\to\infty$.

Fix a unit $\alpha$ and primes splitting completely in its splitting field. A positive lower relative density remains on which a marked reduction $x$ has order greater than $\sqrt p/(\ln p)^2$. All native equalities hold at this mark. On any qualifying mask with $|J|\ge2t$, use the preceding deletion in the finite group. As soon as its guaranteed weight cutoff reaches a fixed $a$, every block of $a$ consecutive positions has at most $b_a(\alpha)$ surviving sites. Any additional site would force a native zero relation in that block, which would survive reduction. There are at most $t$ deleted sites and fewer than $a$ trailing sites, hence
```math
       \frac{r_{n,t,G}(x)}n\le
       \max\left(\frac{2t}{n},\frac{b_a(\alpha)}a+\frac{t+a}{n}\right).
```
Let $n$ grow, then $a$, then take units approaching the infimum $`b_*`$. The positive lower relative density for each fixed unit suffices for the upper bound $`\rho(t,G)\le b_*`$. [Split-prime order bound](the-worst-primitive-relation-count-at-high-order-prime-multipliers.md#why-the-sieve-threshold-disappears-from-the-final-equality).

For a fixed native unit itself these arguments give $r_{n,t,G}(\alpha)/n\to b(\alpha)$, since its full binary dissociated mask always qualifies. Moreover $r_{n,t,G}(x)=r_{n,t,G}(\alpha)$ at every reducing prime outside $X^{o(1)}$ exceptions on the dyad. Only the divisors of the norms of nonzero native signed sums of weight at most $2t$ can change the layer partition. The norm estimate is given below. No order cutoff is needed for this fixed-source comparison.

At the specific Salem unit $\lambda$ of Lehmer, the full list is a restricted $B_2$ set natively because a reciprocal nontorsion unit admits no signed returns of weight at most four. For *every* growing schedule in the theorem the limiting relative mask size at this fixed source lies in
```math
           \frac15\le b(\lambda)\le\frac{\ln\lambda}{\ln2}<0.235 .
```
Every fifth power is binary dissociated since $\lambda^5>2$. The upper bound follows by counting $2^{b_m}$ distinct endpoints in the native embedding box. Thus at high-order prime reductions the two-term test can accept all sites, while testing even the most slowly diverging subset size eventually permits less than a quarter of the positions on the same splitting sequence, outside a relative-density-zero subset. [Four-term exclusion](when-collisions-between-two-binary-blocks-determine-the-shift.md) · [Native Salem rank bounds](../../solved-conjectures/research/lehmer-mahler-measure/periodic-dissociated-powers-and-the-mahler-gap.md).

For bounded $t\le T$, the sparse lift still works. There are at most $A_T$ normalized primitive signed patterns on at most $2T$ terms at any nontorsion unit, uniformly by the finite-rank unit-equation theorem. Indeed anchoring any specified term gives a nondegenerate signed unit equation in at most $2T-1$ variables and rank at most $2T-1$. There are at most $n A_T$ positions for all such patterns up to the choice of overall sign. Keep sites independently with probability $v$, and delete one retained site from each surviving pattern. Since every pattern has at least two sites, the expected remaining size is at least $nv-nA_Tv^2$. A fixed sufficiently small $v=v(T)>0$ yields a positive fraction. Two distinct equal $t$-subsets would have a signed difference containing a primitive pattern of size at most $2T$. [Uniform unit-equation bound, Theorem 6.2](https://doi.org/10.1215/00127094-2009-056).

## Allowing exponentially many representations

Suppose on a subsequence of the splitting primes a mask with multiplicity at most $K^t$ has density at least $\delta>0$. Fix $0<s<\delta$ and split the word into windows of length $m=\lfloor t/s\rfloor$ and a tail. As $m=o(n)$, some full window contains at least $(\delta-o(1))m$ retained sites. Its $t$-subsets run through at most $Y_m(\alpha)$ endpoints even after reduction, since translation of the window scales every sum. Hence
```math
       \binom{\lfloor(\delta-o(1))m\rfloor}{t}\le K^t Y_m(\alpha).
```
Writing $H_2$ for binary entropy in nats and taking limits gives $\delta H_2(s/\delta)-s\ln K\le h(\alpha)$. Using $s=\delta/(K+1)$ yields $\delta\ln(1+1/K)\le h(\alpha)$. This proves the upper bound for $\rho(t,K^t)$. The known native rank inequalities give $`b_*>0`$ if the Mahler gap holds, while $`h_*=0`$ if the gap fails by the embedding upper bound $h(\alpha)\le\ln M(\alpha)$. This proves the equivalence, leaving the existence of the positive fraction open.

## Why testing a typical subset misses large fibers

At a fixed unit of degree $d$ and log Mahler measure $H>0$, every primitive signed word of weight at most $2t$ has exponent diameter at most $D=(2t-1)d\ln(2t)/H$. Across each consecutive gap $g$ the upper subsum divided by its lowest power is a nonzero algebraic integer. Its absolute norm is at most $(2t)^d\exp(-gH)$ using the divided lower subsum at expanding conjugates. This bounds every gap and hence the diameter. A $t$-subset with all gaps greater than $D$ has a unique endpoint among *all* ordinary $t$-subsets. Otherwise, partition its signed difference from a second subset into primitive words. Each part contains at most one removed site. A part with one removed site must contain at least two added sites, since powers are nonzero and distinct. Any further parts only add sites. This contradicts the equality of cardinalities.

A uniform random $t$-subset has a close pair with probability $O_\alpha(t^3\ln(2t)/n)$ by the expected number of such pairs. When $t^3\ln(2t)=o(n)$, almost every $t$-subset therefore has a unique sum. This persists on a positive lower relative density of high-order split primes. For a fixed unit the native and modular sparse equality partitions coincide there after discarding at most $X^{o(1)}$ primes per dyad dividing the norms of nonzero native signed sums of weight at most $2t$ and width $n$. Each such norm has log absolute value $O_\alpha(n+d\ln(2t))$.

For the same marks and full mask, take any fixed $K<1/(M(\alpha)-1)$ when $1<M(\alpha)<2$. The local binomial estimate with $\delta=1$ shows there is a target with more than $K^t$ representations for all sufficiently large widths, since $h(\alpha)\le\ln M(\alpha)<\ln(1+1/K)$. In particular at Lehmer's number $\lambda$ the estimate gives every base strictly below $1/(\lambda-1)>5.6$. A proportion tending to one of singleton subsets and a fiber of more than $5.6^t$ subsets coexist at high multiplicative order. The multiplicity condition in the criterion controls every fiber on the retained positions.
