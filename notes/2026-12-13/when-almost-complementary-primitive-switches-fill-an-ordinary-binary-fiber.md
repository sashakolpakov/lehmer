# When almost complementary primitive switches fill an ordinary binary fiber

Let $Z(X)=\sum_{i<n}X_i a_i$ take values in an abelian group in which doubling is injective. The bits of $X$ are fair and independent. Write $Y$ for the number of endpoints, $L=\ln Y$, $H=H(Z(X))$, and $b$ for the largest number of sites with distinct binary sums. These definitions apply to the ordinary powers in every odd prime cycle, at every width and order.

Within a fiber $F$ join two words when they agree on at most $k$ sites, where $0\le k<n$. Call this graph $G_k(F)$. Its edges have a direct primitive interpretation. The signed difference of the words partitions into disjoint zero subsums minimal for their assigned signs. Conversely, simultaneously flipping any disjoint family of primitive switches compatible with the first word leads to a second word in its fiber. Thus an edge records a packing leaving at most $k$ sites untouched. Every edge is available in both orientations, and repeated descriptions of the same packing outcome give just one edge.

There is a dichotomy for sequences of power lists. If $L/n\to0$, at every fixed $0<\epsilon<1$ every maximal matching of these edges with $k=\lfloor\epsilon n\rfloor$ pairs all but an exponentially small fraction of the fair words. If $L/n$ is bounded below, there is a fixed $\epsilon>0$ for which the **entire fiber** of a random fair word is edgeless except with exponentially small probability. In particular exponential growth is equivalent to a uniform positive lower bound on the mean fraction of sites that must be left unchanged by an endpoint-preserving involution of the fair words. Earlier near-complement estimates find a packing for individual tapes. The matchings here implement a simultaneous reversible pairing and give estimates in both directions. [Near-complement packings with prescribed signs](../2026-12-11/primitive-partitions-with-the-signs-fixed-by-one-normal-binary-sequence.md) · [The ordinary rank and support bounds](../../solved-conjectures/research/lehmer-mahler-measure/growth-between-consecutive-layers-of-prime-cycle-subset-sums.md)

## At a fixed number of untouched sites

Let $A(n,k)$ be the largest size of a cube set having diameter at most $n-k-1$, and let $V_\pm(n,k)=\sum_{j=0}^k2^j\binom nj$. For any maximal matching taken separately on the fibers, with unmatched fair fraction $u_k$, one has

```math
   u_k\le Y\, A(n,k)/2^n\le \exp\!\left(L-\frac{(k+1)^2}{2n}\right),
   \qquad
   \Pr\big[G_k(F(X))\text{ has an edge}\big]\le 2^{-b}V_\pm(n,k).       \tag{1}
```

Indeed the unmatched words of a maximal matching are independent in their fiber graph, and so have diameter at most $n-k-1$. Sum over the fibers. Kleitman's diameter theorem gives $A(n,k)=\sum_{i=0}^d\binom ni$ if $n-k-1=2d$ and $A(n,k)=2\sum_{i=0}^d\binom{n-1}i$ if $n-k-1=2d+1$. The fair binomial tail bound in either parity gives the first inequality in exponential form. One matching order achieves this simultaneity over every $k$: process pairs by increasing number of agreements, accepting a pair if both words are still unpaired. At each threshold its accepted pairs form a maximal matching. Complete it by fixing the unpaired words. [Huang, Klurman and Pohoata, Theorem 1.1](https://arxiv.org/abs/1812.05989)

If words $U,V$ with endpoint $y$ form an edge, then

```math
             2y-\sum_i a_i
                 =\sum_{i:U_i=V_i}(2U_i-1)a_i.                          \tag{2}
```

The possible right sides number at most $V_\pm(n,k)$, and doubling is injective. Each endpoint has probability at most $2^{-b}$ by conditioning on the bits outside a dissociated set. This proves the second part of (1), including for words other than the two that witness the edge. For the dichotomy, $Y\le\sum_{i\le b}\binom ni$ implies $b\ge\delta n$ for some fixed $\delta>0$ at positive growth. Choose $\epsilon>0$ with $h_2(\epsilon)+\epsilon\ln2<\delta\ln2$, where $h_2$ is the binary entropy in nats. Then (1) gives the exponential upper bound on finding an edge.

## A reversible weighted packing criterion

Let $u$ be the minimum, over all endpoint-preserving involutions $\pi$ of the cube, of the expected fraction of agreements between $X$ and $\pi(X)$. Fixed points count as $n$ agreements. The finite estimates

```math
           u\le 2\sqrt{2H/n},
           \qquad H/n\le h_2(u)+u\ln2                              \tag{3}
```

hold for every binary list as above. For the upper bound, a fiber of mass $m$ has relative entropy $\ln(1/m)$ against the uniform cube. Couple its uniform word with an unrestricted fair word by coupling the next bit maximally at each step. The expected discrepancy in that bit is the expected absolute bias conditional on the earlier fiber bits. Pinsker's inequality at one bit, the entropy chain rule, and Cauchy–Schwarz bound the total expected Hamming distance by $\sqrt{n\ln(1/m)/2}$. Complementing gives the same estimate for the reflected fiber. Gluing the two couplings through the unrestricted uniform word gives a coupling of two uniform fiber words with expected number of agreements at most $\sqrt{2n\ln(1/m)}$. The uniform-marginal coupling matrix is a convex combination of permutation matrices after scaling, so some permutation of the fiber meets this bound.

Round each permutation cycle independently to an involution. An even cycle can choose one of the two alternating matchings, with expected agreement cost equal to the sum $C$ around its directed edges. On an odd cycle of length $s$, every bit coordinate agrees across at least one edge, since a cyclic binary sequence has an even number of bit changes. Thus $C\ge n$. Leave a uniformly chosen vertex fixed and pair the others consecutively. Their expected total cost is $n+(1-1/s)C\le2C$. This also covers fixed points. Average over fibers and use concavity of the square root. The parity issue already occurs in the three-word fiber $000,101,011$ of the list $1,1,-1$ in an odd prime field of order at least five. A three-cycle costs three agreements in total and the best involution there costs five.

For the lower estimate, encode $Z(X)$ by the ternary vector from (2) with $V=\pi(X)$. Its expected number of nonzero entries is $nu$; entropy subadditivity and concavity bound its entropy by $n[h_2(u)+u\ln2]$. This proves (3). Since $b\ln2\le H\le L$ and the rank support bound applies, $u\to0$ if and only if $L/n\to0$. The involution measures the greatest total number of sites coverable by pairings across the whole collection of fibers, with each input word accounted for at its fair mass.

## The fractional chromatic number and the shortest odd cycle

Each odd cycle with $s$ edges in $G_k(F)$ satisfies $sk\ge n$, by summing the coordinate agreement argument. For $k>0$ its odd girth is therefore at least $n/k$, including the convention of infinite odd girth. The fractional chromatic number obeys

```math
     \frac{|F|}{A(n,k)}\le\chi_f(G_k(F))\le\frac{2^n}{A(n,k)}.        \tag{4}
```

The first bound uses the independence number. For the second, translate one maximum diameter set by every cube vector using coordinatewise addition modulo two. Giving each translate weight $1/A(n,k)$ covers every vertex with total weight one. Restrict the cover to $F$. Thus the upper bound is attained in the full cube.

In fact typical slowly growing fibers attain both the full cube's fractional chromatic exponent and the asymptotically smallest permitted odd girth. More precisely, let

```math
         k=o(n),\qquad \frac{k^2}{n}\gg L+\ln(2n)
         \quad\text{with the ratio tending to infinity}.
```

Then with fair probability tending to one, in the same endpoint fiber,

```math
        \ln\chi_f(G_k(F))=(1+o(1))\frac{k^2}{2n},\qquad
        \mathop{\mathrm{odd\ girth}}(G_k(F))=(1+o(1))\frac{n}{k}.         \tag{5}
```

Such a $k$ exists whenever $L=o(n)$. For the chromatic assertion, the mass of endpoints whose fiber has fair mass below $e^{-L-v}$ is at most $e^{-v}$, for any $v>0$. Take $v\to\infty$ with $v=o(k^2/n)$. The exact diameter bound and the binomial estimate from its largest term give $\ln(2^n/A(n,k))=(1+o(1))k^2/(2n)$: Stirling costs $O(\ln n)$, and the binary relative entropy is $\frac12(k/n)^2+O((k/n)^4+1/n)$. Apply (4).

For the odd girth upper bound, any prescribed list of $s$ cube words can be translated by one common cube vector and then corrected, word by word, into a fiber of mass $m$ using at most

```math
       R=\left\lceil\sqrt{n\ln(1/m)/2}+\sqrt{n\ln(2s)/2}\right\rceil
```

bit changes per word. A uniformly translated word is fair. Its distance to the fiber has bounded coordinate differences one and mean at most $\sqrt{n\ln(1/m)/2}$, by the coupling used for (3). Bounded differences and a union bound over the $s$ words give the claim. For typical fibers above, replace $\ln(1/m)$ by $L+v$ and $s$ by $n$ in this formula, giving a common $R=o(k)$. Take the smallest odd $s\ge3$ with $\lceil n/s\rceil+2R\le k$. It is at most $n$ eventually and satisfies $s=(1+o(1))n/k$.

Partition the sites as equally as possible among the $s$ edges of an abstract odd cycle. At each site make its cyclic sequence of bits alternate on every edge except the one to which that site was assigned. This is consistent because $s-1$ is even. Adjacent cube words thus agree at most $\lceil n/s\rceil$ times. A common translation and the individual corrections give a closed walk in $G_k(F)$ of odd length $s$, since the adjacent agreements increase by at most $2R$. Any odd closed walk contains an odd cycle of no greater length. This proves (5). The cycle may also be required to pass through the sampled fair word, with probability tending to one. Start the template at the zero word and use $X$ as its translation. Conditional on $X\in F$, the probability of any bad translated row is at most $1/m$ times its unconditional probability, where $m=|F|/2^n$. For fibers of mass at least $e^{-L-v}$, the union over $s\le n$ rows has conditional failure probability at most $e^{-v}$ at the common radius
```math
        R=\left\lceil\sqrt{n(L+v)/2}+\sqrt{n(L+2v+\ln(2n))/2}\right\rceil=o(k).
```
Choose $s$ using this radius as above and keep the starting word $X$ fixed. Distinct template rows are separated by at least $2\lfloor n/s\rfloor$: across a positive even number of steps they differ on all the groups of the traversed edges, and across an odd number strictly smaller than $s$ they differ on the groups of all the other edges. There are at least two such groups in each case. The corrected words therefore remain distinct, since $2R=o(n/s)$. This proves the same odd-girth asymptotic for the shortest odd cycle through a typical fair word.

## A binary rank test on sparse representations of the centered target

For a given centered target $z=2y-\sum_i a_i$, take all signed representations $`e\in\{-1,0,1\}^n`$ of $z$ on at most $k$ sites. To each support $D$ assign the binary column $(1,\mathbf1_D)$ of dimension $n+1$. Write $j(z,k)$ for the least number of distinct columns summing over $\mathbb F_2$ to $(1,\mathbf1_{[n]})$, with value infinity if this column lies outside their span. This test uses only signed representations of $z$ in the original group and binary linear algebra on their supports. It does not require queueing all words in the fiber or deciding which signed patterns can be performed in succession.

Every finite $j(z,k)$ is odd and at least $n/k$ when $k>0$. An odd closed walk of length $s$ in $G_k(F_y)$ supplies such a binary sum using at most $s$ columns. Its signed agreement vector on each edge represents $z$ by (2); every coordinate agrees on an odd number of the edges. Duplicate columns can be discarded in pairs. In fact failing the binary span test gives a two-coloring of this graph by a parity of the word's bits. Separation over $\mathbb F_2$ gives a functional $(c,v)$ taking zero on the columns and one at $(1,\mathbf1_{[n]})$. Thus $v\cdot (\mathbf1_{[n]}+\mathbf1_D)=1$ for each agreement mask; the two endpoint words of the edge receive opposite values of $v\cdot X$.

For an odd integer $s\ge3$ and $R=\lfloor(k-\lceil n/s\rceil)/2\rfloor\ge0$, the fair random centered target satisfies the finite bounds
```math
 \Pr\{j(z,k)>s\}\le (s+1)Y e^{-R^2/(2n)},\qquad
 \Pr\{j(z,k)<\infty\}\le 2^{-b}V_\pm(n,k).                           \tag{6}
```
For the first bound the total fair mass of fibers of density below $e^{-R^2/(2n)}$ is at most $Y e^{-R^2/(2n)}$. For each larger fiber the mean distance of a uniform cube word to it is at most $R/2$. For each of the $s$ template rows above, translated by the same fair $X$, the probability of a distance greater than $R$ to that specific fiber is at most $e^{-R^2/(2n)}$. Taking the union over rows and fibers proves the first bound since a corrected template gives an odd closed walk. The second bound uses the count of sparse signed values and the endpoint peak as in (1); one representation is necessary even for span membership.

Consequently for each fixed odd $s\ge3$ and any fixed $k/n\to\kappa$ strictly between $1/s$ and $1/(s-2)$, slowly growing lists have $j(z,k)=s$ with probability $1-e^{-\Omega_{s,\kappa}(n)}$. This is the least value allowed by oddness and the total capacity of the masks. Conversely at positive growth there is a fixed $\kappa>0$ for which $j(z,\lfloor\kappa n\rfloor)$ is infinite with all but exponentially small probability. One uniform positive failure probability for span membership at a fixed $\kappa>0$ suffices for a uniform positive growth exponent, by choosing any fixed odd $s>1/\kappa$ in (6).

The extra information required to reconstruct an actual odd closed walk also has a description on the sparse signed representations. Put a signed representation of $z$ on each edge $j$ of an abstract odd cycle, indexing edges cyclically. Each site must occur on an odd number of edges. If successive occurrences at the site are edges $j$ and $j+d$ going around the cycle, the sign at the latter must be $(-1)^{d-1}$ times the former, including the wrap. These conditions are necessary and sufficient. At a recorded edge use the designated sign on both vertices at that site; between these edges flip the sign at every step. The conditions make the site assignments consistent. If the resulting sign-row readings are $S_j$, then $S_j+S_{j+1}=2z$ by construction. Odd closure and injective doubling force all $S_j=z$. Passing back to binary words gives the walk with precisely the prescribed agreements. Under (5) its total multiplicity above the one required occurrence per site is $o(n)$.

## Independent reversible switches on disjoint blocks

Partition the sites into $s$ blocks of sizes $m_j$ differing by at most one and choose the distance-first greedy involution separately within every block, using its own endpoint fibers. The resulting $s$ permutations of the full cube commute and preserve every endpoint and the uniform word measure. For any $0\le a<\min m_j$, with probability at least
```math
            1-s\,Y\exp\big[-(a+1)^2/(2\lceil n/s\rceil)\big]
```
all $s$ partners change at least $m_j-a$ sites in their blocks, by (1) and a union bound. Each block support can be switched independently of the others on the same orbit, so the orbit of the sampled word consists of $2^s$ distinct words. Distances in this orbit are exactly sums of the sizes of the switched supports. When $s(L+\ln n)=o(n)$, one can take $a=o(n/s)$ with failure probability tending to zero. Every distance then agrees to relative error $o(1)$ with the $s$-cube Hamming distance multiplied by $n/s$, simultaneously for all pairs in the orbit.

If $s\ge3$ is odd, toggle all except one of these block generators at each of $s$ steps, omitting each generator exactly once. Each generator acts $s-1$ times, closing a simple cycle through the sampled word. Each site in the switched supports stays fixed across exactly its one omitted edge; the remaining at most $sa$ sites stay fixed along the whole cycle. Every edge consequently has at most $\lceil n/s\rceil+sa$ agreements. At $s^3(L+\ln n)=o(n)$ one may choose $sa=o(n/s)$ with failure probability tending to zero. This gives near-optimal odd cycles with a single common set of exceptional sites and one commuting group action on all words. A uniform arithmetic obstruction to the typical fiber graphs or these switchings at growing high-order prime multipliers remains to be proved.
