# What is lost when disjoint sparse groups are added at one prime

Put $n=\lceil\log_2p\rceil$, take $x\in\mathbb F_p^\times$ of order greater than $2n^2$, and let $S_n(x)$ be the ordinary binary sumset on its first $n$ powers. Partition $K=tk\le n$ uniformly sampled sites into $t$ labeled groups of $k$ sites each. Write $A=(A_1,\ldots,A_t)$ for the groups, $X_i=\sum_{a\in A_i}x^a$, $X=(X_1,\ldots,X_t)$, and $Y=\sum_iX_i$. All competing representations below use distinct sites from the original $n$ positions.

For some absolute $c_0,c_1>0$, at each sufficiently large prime **either** $|S_n(x)|\ge\exp(c_0n)$ **or** the following estimates hold simultaneously for all $2\le k\le c_1(\ln n/\ln\ln n)^{1/4}$ and $tk\le n$. With probability $1-O(k^2/n)$, every $A_i$ is the unique $k$-subset giving $X_i$, even when decoded separately against the entire list. The mean uncertainty about all groups given their separate sums satisfies

```math
 H(A\mid X)\ \ll\ k^3\ln(2n)/n=o(1).                                    \qquad (1)
```

Consequently the information lost in adding these readings has the finite estimate

```math
 H(X\mid Y)=\ln\frac{K!}{(k!)^t}
       +\ln\binom nK-H(Y)+O\left(\frac{k^3\ln(2n)}n\right).             \qquad (2)
```

The first term counts ways of labeling one fixed union. The difference of the next two terms is the conditional entropy of its underlying $K$-subset given its scalar sum. Thus at a slow multiplier this latter uncertainty survives in addition to the cost of forgetting the labels, even when all the component sums decode simultaneously. For instance if $\ln|S_n(x)|=o(n)$ and $K/n\to1/2$, the excess over the label cost is $(\ln2-o(1))n$. This calculation is for a random partition without replacement in the actual prime group.

## Counting the first switches

The finite-prime cost-five estimate says that the presence in the window of any nonzero signed relation of cost at most five implies $|S_n(x)|\ge\exp(c_0 n)$ for an absolute $c_0>0$. Here cost is the sum of the absolute values of the collected coefficients. Work in its remaining case. For $k\ge2$ form the family $\mathcal D$ of three-site subsets $U$ which have a different three-site subset $V$ with the same sum. Such $U,V$ are disjoint since a common site would give a relation of cost at most four. Put $D=|\mathcal D|$. We have $D=O(n)$, and each site lies in only $O(1)$ of these triples. Indeed, in a six-term collision every proper nonempty zero subsum would have cost at most five. Anchor any one specified site, then the other five signed powers give a nondegenerate solution at a prescribed nonzero target. The uniform logarithmic-window unit-equation bound applies. [Cost through five at every eligible prime](../../solved-conjectures/research/lehmer-mahler-measure/which-relations-of-cost-six-can-occur-at-a-slow-multiplier.md) · [Prescribed-target bound, equation (4)](../../solved-conjectures/research/lehmer-mahler-measure/how-much-two-minimal-signed-relations-can-overlap.md#a-prescribed-sum-of-powers)

For one uniform $k$-subset let $P_k$ be the probability of another $k$-subset with the same sum. Using falling factorials, with $(k)_3=0$ for $k<3$, one has

```math
 P_k=D\frac{(k)_3}{(n)_3}
          +O\left(\frac{k^4}{n^3}+\frac{k^6}{n^4}\right).               \qquad (3)
```

To prove this, cancel common sites in a collision and split the signed difference into minimal vanishing subsums of labeled sites. The sum has equally many plus and minus signs. Some minimal part has at least as many plus signs as minus signs. A part of size $s$ therefore specifies at least $\lceil s/2\rceil$ selected sites, and $s\ge6$. At $s=6$ with exactly three selected sites it specifies an element of $\mathcal D$. All other parts that meet this sign condition specify at least four sites.

There are at most $n\exp(Cs^5\ln(2s))$ minimal ordered signed parts of size $s$ at this prime. The bound allows all choices of signs and sites. For $s\le8$ this costs $O(n)$ parts and hence $O(n(k/n)^4)$ for the cases with at least four selected sites. For $9\le s\le 2k$, take $c_1$ small enough that $Cs^5\ln(2s)\le(s/50)\ln n$. Also $k\le n^{1/100}$ for large $n$. The sum of the bounds $n^{1+s/50}(k/n)^{\lceil s/2\rceil}$ over this range is $O(n^{-3})$. This proves the upper bound by a union bound over triples. [Minimal-relation count uniform in the arity, equation (2)](../../solved-conjectures/research/lehmer-mahler-measure/sparse-subsets-in-the-original-prime-cycle-window.md#counting-signed-relations-with-repetitions)

For the lower bound choose one alternative $V_U$ for each $U\in\mathcal D$. If the word contains $U$ and avoids $V_U$, it can switch. The probability cost of containing $U$ and touching $V_U$, summed over all $U$, is $O(n(k/n)^4)$. Two different overlapping triples have union size at least four and give only $O(n)$ pairs by the bounded incidence at each site. The disjoint pairs contribute $O(n^2(k/n)^6)$. The two-term inclusion-exclusion estimate gives (3).

Let $P_{\rm any}$ denote the probability of any individually ambiguous group in the random partition. Dependence between groups permits the estimate

```math
 P_{\rm any}
 = t D\frac{(k)_3}{(n)_3}
   + O\left(t\frac{k^4}{n^3}+t^2\frac{k^6}{n^4}\right).                \qquad (4)
```

For the upper bound sum (3). For the lower bound use the triple switches in distinct labeled groups. Two specified triples occurring in different groups must be disjoint, and the probability that they occupy those two specified groups is $(k)_3^2/(n)_6$. Summing the pair intersections and the within-group costs just estimated gives (4). If $D=0$, the proof of the upper bound gives the smaller error $P_{\rm any}=O(tk^4/n^3)$. In every case $P_{\rm any}=O(k^2/n)$ since $D=O(n)$ and $t\le n/k$.

Each $A_i$ is uniform on all $\binom nk$ subsets. Given its own reading it is uniform in the corresponding fiber. The conditional entropy is zero at a uniquely represented reading and at most $\ln\binom nk$ elsewhere. Therefore $H(A\mid X)\le\sum_i H(A_i\mid X_i)\le tP_k\ln\binom nk$, which proves (1). The deterministic maps $A\mapsto X\mapsto Y$ give $H(X\mid Y)=H(A)-H(A\mid X)-H(Y)$. The number of equiprobable $A$ is $\binom nK K!/(k!)^t$, proving (2).

## The first information loss for the full labeled tuple

For fixed $k$, decreasing the absolute constant $c_0$ in the first alternative yields an explicit first correction. In its remaining case,

```math
 H(A\mid X)=(\ln2)tD\frac{(k)_3(n-K)_3}{(n)_6}
                  + O_k\left(\frac{\ln(2n)}{n^2}\right).                 \qquad (5)
```

The probability that $X$ has more than one preimage among the disjoint labeled assignments equals the same main term without $\ln2$, with error $O_k(n^{-2})$. In particular if all sites are used, a single isolated triple switch cannot change an assignment while preserving its tuple.

Here we use the stronger original-width result that three distinct normalized signed returns of cost at most six already imply exponential full support, also when their spans are bounded by a fixed multiple of $n$. Normalization allows an integer translation and an overall sign. It follows that each ambiguous three-site subset has exactly one alternative. Indeed three different triples at the same endpoint give three pairwise six-term relations. The triples are disjoint and their endpoint is nonzero by the cost-five exclusion. Two triples in this fiber cannot be integer translates of one another, since translation by $u$ multiplies the nonzero endpoint by $x^u$ and $0<|u|<n$. Consequently the three relations are distinct even after normalization. [Coexistence theorem for six-term relations](../2026-12-09/which-six-term-returns-can-coexist-at-one-prime.md)

In fact write $\mathcal B$ for the at most two normalized returns occurring in the window with three positive and three negative distinct sites, and let $L_F$ be the span of $F\in\mathcal B$. Then $D=2\sum_{F\in\mathcal B}(n-L_F)$. Each translate fitting inside the window contributes two triples. No triple can be counted twice since it has just one alternative and the unordered pair determines both the normalized return and its translation.

Let $M$ count all occurrences of triples from $\mathcal D$ in the sampled labeled groups. Let $Z$ count occurrences in a group of the selected side of a minimal part having at least as many selected as alternative sites and at least four selected sites, counting its possible signs and remaining positions. The estimates for (3) and (4) give $\mathbb E Z=O_k(n^{-2})$ and $\mathbb E[M(M-1)]=O_k(n^{-2})$. Except on the event $Z>0$ or $M\ge2$, there is at most one group that can have an alternative. Any change there must consist of exactly one three-for-three switch. After removing a balanced part from a collision the remainder would still be balanced, requiring another sign-majority part if nonempty. The switch is feasible for the whole assignment exactly when the three alternative sites are outside the union of its $K$ chosen sites.

Since the assignments are equiprobable, $H(A\mid X)$ is the expected log of the number of assignments in the tuple fiber. On the exceptional event that log is at most $(M+Z)\ln\binom nk$, by ignoring all disjointness restrictions on the potentially ambiguous groups. The expectation of $(M+Z)$ on the event is $O_k(n^{-2})$, using $M\le1$ or $M\le M(M-1)$ and the two preceding estimates. On its complement the log is $\ln 2$ per feasible switch. Counting all individual feasible switches in its place changes the expectation by $O_k(n^{-2})$ before the log error. For each possible selected triple $U$ and each group, the probability of containing $U$ is $(k)_3/(n)_3$. Conditional on this event the other $K-3$ occupied sites form a uniform subset of the $n-3$ remaining sites. The probability that its unique alternative stays unused is $(n-K)_3/(n-3)_3$. This gives (5) and the probability assertion.

## A complete partition and the first ambiguity involving several groups

Suppose $K=n=tk$, $k\ge3$ is fixed, and the small-support alternative holds with the constant in (5). The probability that another labeled partition has exactly the same tuple $X$ is

```math
 \frac{D}{2}\frac{(t)_2(k)_3^2}{(n)_6}+O_k(n^{-5}).                     \qquad (6)
```

Thus the first possible joint ambiguity exchanges two equal-sum triples between two different groups. If $D$ is proportional to $n$, the probability has order $n^{-3}$. If $D=0$, it is $O_k(n^{-5})$. With $k=o((\ln n/\ln\ln n)^{1/4})$, the same main term holds with absolute error $n^{-5+o(1)}$.

To see which other changes must be counted, compare two complete partitions with the same tuple. In each changed row subtract the two sets, assigning the plus sign to a departing site, and decompose its signed difference into minimal zero sums. These parts have size between $6$ and $2k$. Every moved site occurs exactly twice in the entire comparison, in two different rows with opposite signs. Join two parts if they share a site. A connected component with $h$ parts then has $u$ distinct sites, with $2u$ total occurrences and $u\ge3h$. Of the positive sides of its parts, let $r\le h$ be nonempty. These positive sides partition its $u$ sites. Each must lie within a single original group.

For fixed $k$ there are at most $n C_k^h$ candidate connected components of size $h$. There are at most $n C_k$ possible initial parts, and at most $C_k$ parts meeting any given part by the anchored unit-equation estimate. Connectivity lets one enumerate through a rooted ordered spanning tree, with at most $4^h$ tree shapes. Two opposite orientations of the same support count as distinct parts. No oriented part can be repeated since each site occurs once with each sign. For designated parts, the probability that their $r$ positive sides are monochromatic in the partition is at most $t^r k^u/(n)_u\le e^u(k/n)^{u-r}$. This follows by assigning groups to sides and distinct slots to sites, and using $(n)_u\ge(n/e)^u$ for $u\le n$. Here $u\le kh$ and $u-r\ge2h$. Summing the expected candidate counts over $h\ge3$ costs $O_k(n^{-5})$.

A component with two parts consists of one signed relation and its negative on the same sites. Two disjoint components of this type cost $O_k(n^{-6})$ in total, since there are $O_k(n^2)$ choices and their disjoint positive sides impose at least eight color equalities. With just one component in the whole change, it must transfer equally many sites each way to preserve the cardinalities of the two groups. Both sides are nonempty since otherwise those cardinalities change. A balanced relation of size at least eight costs $O_k(n^{-5})$ after summing over the possible $O_k(n)$ choices. This leaves the balanced six-site relations in (6).

For each unordered pair of equal-sum triples the probability of their lying wholly in two different groups is $(t)_2(k)_3^2/(n)_6$. Such a placement always permits the exchange. The number of these unordered pairs is $D/2$ by uniqueness of the partner triple. In bounding intersections of two exchange events, disjoint supports cost $O_k(n^{-6})$ in total. There are $O_k(n)$ overlapping pairs of supports by bounded incidence. Their four triples are distinct. Link the triples sharing sites, so triples in each connected component must be monochromatic together. A component containing both sides of one exchange makes the two events incompatible. Otherwise its size is at most two. Two overlapping distinct triples impose at least three equalities of colors, and a singleton triple imposes two. Hence compatible overlaps impose at least six equalities and cost $O_k(n^{-5})$ after summation. Inclusion-exclusion proves (6).

For the asserted varying-$`k`$ error, enumerate by the sizes $s_1,\ldots,s_h$ of the parts in the rooted tree. Anchoring each new part at one of its parent's sites gives at most
$n(2k)^{h}4^h\prod_i\exp(C s_i^5\ln(2s_i))$ choices for prescribed sizes. There are at most $(2k)^h$ choices of the sizes. Since $\sum_i s_i=2u$, the nonpolynomial factor is $\exp(o(u\ln n))$ uniformly in this range. Factors $k^{O(u)}$ can be absorbed in the same error. Thus the expected count with $h\ge3$ is bounded by the sum of $n^{1-(1-o(1))(u-h)}$ over $h$ and $u\ge3h$. This is $n^{-5+o(1)}$. For two disjoint two-part components the corresponding starting factor is $n^2$ and $u-r\ge8$, and a single balanced component of size at least eight has $u-r\ge6$. The same estimates apply. The overlap calculation for the leading triples involves only bounded arities and factors $k^{O(1)}$.

## Merging the groups on the same sample

Use a single random permutation of the $n$ positions. At every dyadic size $k=2^j$ take the consecutive full groups of that size in this ordering. When the cost-five alternative is absent, the probability of any individually ambiguous group at any size up to $k_0\le c_1(\ln n/\ln\ln n)^{1/4}$ is $O(k_0^2/n)$ by summing the geometric progression from (4). Singleton groups decode by the order condition. The conclusion applies throughout this initial part of a binary merging tree without resampling the groups.

In the other direction let $B=\ln |S_n(x)|$. A uniform $k$-subset is uniquely represented with probability at most $e^B/\binom nk$. Hence every full group at a size with $\ln\binom nk\ge B+\ln n+u$ is ambiguous with probability at least $1-e^{-u}$ as an event simultaneous over the groups at that size. Indeed there are at most $n$ groups. At a putative sequence with $B=o(n)$, $B\gg n(\ln\ln n/\ln n)^3$ from the known all-prime lower bound. For every fixed $\varepsilon>0$, taking $k=\lceil(1+\varepsilon)B/\ln(n/B)\rceil$ gives $\ln\binom nk\ge(1+\varepsilon/2)B$ for large $n$. If a dyadic size is required, round up to the next power of two. This brackets the first loss of individual decodability on the same random ordering. Extending unique decoding to some fixed positive density with nonnegligible probability, or obtaining a fixed positive rate after multiple representations appear, remains open. [All-prime support bound at logarithmic width](../2026-12-12/the-dobrowolski-constant-in-long-ordinary-words-at-every-prime.md)
