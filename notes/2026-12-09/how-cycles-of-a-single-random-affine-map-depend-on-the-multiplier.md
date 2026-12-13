# How cycles of a single random affine map depend on the multiplier

Independently choose a fair bit $B_v$ at every vertex of $\mathbb F_p$ and use the single map $F(v)=yv+B_v$ at all times. Put $n=\lfloor\log_2p\rfloor$, $q=\operatorname{ord}_p(y)>p^{1/3}$ and $a=\lceil n/2\rceil$. Write $N_j$ for the number of length-$j$ cycles of $F$. For every $2n\le U=o(\sqrt p)$, uniformly in the multiplier, the joint law of all the counts $(N_j)_{a\le j\le U}$ has total variation distance $o(1)$ from independent Poisson variables of means $1/j$. In particular the probability of a cycle between $a$ and $2n$ tends to $3/4$ at every eligible multiplier. The coarse length law is therefore common even to multipliers with very different original subset-sum growth.

The vertex labels contain more information. Rank vertices by $\sum_{j=1}^{2n}P^j(v,v)$, where $P$ chooses a fresh fair affine arrow at every step. Use least-residue order for ties. Let $K$ be the first prefix size such that a sample of the single map $F$ has probability at least $1/2$ of containing a cycle of length in $[a,2n]$ entirely in the prefix. Uniformly,
$$
 \ln K=h_n+O\!\left(\sqrt{(h_n+1)\ln(2n)}+\ln(2n)\right),
$$
where $h_n$ is the Shannon entropy in nats of the ordinary fair subset sum at width $n$. The same bounds hold for the minimum over arbitrary vertex sets. Thus a polynomial lower bound for this median size, on a density-one set of primes at every eligible multiplier, is equivalent to Lehmer's conjecture. There is also a different experiment in which the map is refreshed at each stage. There the deviation of the unlabelled fixed-point count from its Poisson limit already gives the collision exponent. [Fixed-point calculation for refreshed maps](what-the-fixed-points-of-a-random-affine-composition-count.md)

## Counting possible intersections

Denote the fair endpoint law at width $j$ by $\mu_j$ and its largest atom by $M_j$. The latter decreases with $j$ by convolution. When $q\nmid j$, each fair $j$-bit tape closes at one start, and cyclic rotation gives the same scaled endpoint law at every stage. Every possible simple directed cycle $C$ of length $j$ occurs in $F$ with probability $2^{-j}$ and has exactly $j$ rooted tapes. Two different such cycles sharing a vertex cannot both occur in a function. Events on disjoint vertex sets depend on disjoint bits.

First consider only $j\in[a,2n]$, so $q>2n$ for large $p$. Two visits to one vertex in a closed $j$-tape require the two independent complementary blocks to have the same fixed point. At least one block has length $\ge\lfloor n/4\rfloor$, giving a probability at most $M_{\lfloor n/4\rfloor}$ at each pair of stages. Thus in independent samples of $\operatorname{Poi}(1/j)$ rooted fair tapes per length, the expected total number of nonsimple tapes is $O(n^2M_{\lfloor n/4\rfloor})$. After forgetting the first position, Poisson splitting on the simple tapes gives independent Poisson variables of mean $2^{-j}$ on the actual cycle labels.

Use intersection of vertex sets as the dependency graph for cycle indicators. The sum of products of the probabilities of adjacent events, with diagonals included, is at most $O(n^2M_a)$. Indeed at two lengths $i,j$, the sum is at most $1/(ij)$ times the probability that independent closed tapes of those lengths intersect. Their $ij$ pairs of positions each have collision probability at most $M_{\max(i,j)}$. The distinct adjacent joint probabilities and the outside-neighborhood dependence terms are zero. The point-process form of the Chen–Stein theorem now couples the actual simple cycle collection to the independent tapes with total variation error $O(n^2M_{\lfloor n/4\rfloor})$. By the every-prime dissociated-set bound this decays faster than $n^{-A}$ for every fixed $A$. The coupling controls arbitrary deterministic vertex restrictions and subbands. [Arratia, Goldstein and Gordon, Theorem 2](https://doi.org/10.1214/aop/1176991491) · [Dissociated positions, equation (4)](../../solved-conjectures/research/lehmer-mahler-measure/gaussian-spectral-moments-of-short-geometric-progressions-in-every-prime-field.md#a-tail-estimate-from-a-dissociated-subset)

## Extending the range of lengths

Set $s=n^3$. For every sufficiently large prime and every eligible multiplier, $M_j\le 2/p$ for $j\ge s$. The general affine mixing bound with fair digits and $\delta=p^{-2}$ gives $p\|\mu_j-u\|_2^2\le\delta^2$ for $j\ge s$, where $u$ is uniform. Its mixing-time upper bound is $O((\ln p)^2(\ln\ln p)^5)=o(n^3)$ and its order condition is satisfied. [General mixing bound, Theorem 5](https://arxiv.org/pdf/1909.09053#page=7)

Set aside the multiples of $q$ temporarily. For $j\le 2s$, the preceding self-intersection estimate still applies with the old bound $M_{\lfloor n/4\rfloor}$ because $2s<q$. For $j>2s$ and a cut into two blocks, if neither block length is divisible by $q$, the larger block has peak at most $2/p$. If one length is divisible by $q$, that block must have zero translation for a repeat and its length is at least $q>s$. This also has probability at most $2/p$. The total expected nonsimple count in the independent tapes is now $O(s^2M_{\lfloor n/4\rfloor}+U^2/p)$. For two independent closed tapes at lengths $i,j$ neither of which is a multiple of $q$, the cost per pair of stages is at most $2/p$ as soon as one length exceeds $s$. The dependency graph estimate has the same total bound.

At a length $j$ divisible by $q$, the full rooted trace is $p\mu_j(0)\le2$. Hence the probability that the actual map contains any simple cycle at such a length in the band is at most $2(1+\ln U)/q$. The omitted independent Poisson counts have total mean at most $(1+\ln U)/q$. This proves the joint approximation with total error
$$
 O\!\left(n^6 M_{\lfloor n/4\rfloor}+U^2/p+(1+\ln U)/q\right).
$$

## Localizing at the original width

For a vertex set $B$, let $P_B$ kill the fresh-arrow walk on leaving $B$. Write $H_B=\sum_{j=a}^{2n}\operatorname{tr}(P_B^j)/j$. In the independent tape samples the number lying wholly inside $B$ has exactly the Poisson law of mean $H_B$. The coupling gives
$$
 \Pr(F\text{ has a cycle in }B\text{ of length in }[a,2n])
       =1-e^{-H_B}+O(n^2 M_{\lfloor n/4\rfloor}).
$$
For the whole graph $H_B=\sum_{j=a}^{2n}1/j\to\ln4$. For the median, $\sum_{j=a}^{n}1/j=\ln2+O(1/n)$; removing or adding a sufficiently large fixed number $C$ of terms at the upper end gives a margin of at least $1/n$ on either side. The information-content estimate for binary sums gives the following two bounds from the ranked-prefix proof. Writing $A=C'(\sqrt{(h_n+1)\ln(2n)}+\ln(2n))$, any set of size at most $\exp(h_n-2A)$ has closed-start mass at most $n^{-3}$ at all lengths from $n-C$ to $2n$. The first $\min(p,\lceil 2n\exp(h_{n+C}+A)\rceil)$ ranked vertices contain every vertex of a closed tape with probability at least $1-jn^{-4}$ at each $j\le n+C$. The former follows by contraction of the sum of the largest atom masses under convolution; the latter uses a union bound over cyclic positions. These errors and the Poisson approximation fit within the harmonic margins, giving the asserted crossing. [Ranked-prefix estimates and concentration](a-single-abel-determinant-threshold-for-the-original-affine-walk.md#recovering-the-entropy-from-the-crossing)

At eleven prime and multiplier choices with $p\le17$ and $q>2n$, enumeration of all 172,288 maps and comparison over all 172,288 vertex-set cases verified the cycle-event probabilities and the zero-event dependency bound. Every one of the 184 simple cycle labels of length $j$ occurred in exactly $2^{p-j}$ maps.
