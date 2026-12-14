# What disjoint disagreement supports recover about original binary sums

Take a list of $a$ steps in an abelian group. Draw two independent fair binary words and condition their subset sums to agree. Record the sites at which their bits differ. From $s$ independent repetitions of this experiment, let $\Pi_s$ be the probability that the $s$ recorded sets are pairwise disjoint. With unconditioned pairs this probability is $B_s=((s+1)/2^s)^a$.

Write $\mu$ for the probability law of one endpoint, $c=\sum_y\mu(y)^2$ for the probability that two fair endpoints agree, and $\gamma=-a^{-1}\ln c$. Then the following bounds hold for every integer $s\ge1$:

```math
 \max_{0\le j\le s}\left[j\gamma+\ln\frac{s-j+1}{s+1}\right]
 \ \le\ \frac1a\ln\frac{\Pi_s}{B_s}\ \le\ s\gamma.                \tag{1}
```

In particular $\Pi_s\ge B_s$, and $\gamma>\ln(1+1/s)$ guarantees an exponential increase over $B_s$. The lower bound in (1) is sharp at every fixed exponent $0<\gamma<\ln2$ for lists of distinct nonzero steps in prime cyclic groups.

For the original list $1,x,\ldots,x^{a-1}$, let $D$ be the largest number of positions whose subset sums are all distinct. At any fixed $s$, an observed $\Pi_s\ge B_s e^{sa\eta}$ guarantees $D\ge a h^{-1}(\eta)$, where $h$ is the natural binary entropy and its inverse takes values in $[0,1/2]$. Conversely, $D\ge\delta a$ implies $\gamma\ge\delta\ln2$. Taking $s=\lceil2/(\delta\ln2)\rceil$ and $j=1$ in (1) gives $\Pi_s\ge B_s\exp(a\delta\ln2/2)$. These are finite tests on the original positions. Their fixed positive enhancement for every eligible multiplier remains open.

## Conditioning favors disjoint supports

For a set of sites $T$ write $c_{T^c}$ for the collision probability using only the other sites. Conditional on equal endpoints, the probability the two words agree bit for bit on $T$ is exactly $2^{-|T|} c_{T^c}/c$. The full endpoint law is the convolution of its two restrictions. Convolution with a probability measure contracts the squared $\ell^2$ norm, by convexity under translations. Thus $c\le c_{T^c}$ and this avoidance probability is at least $2^{-|T|}$.

Replace an unconditioned disagreement support by a conditioned one, keeping the other $s-1$ supports fixed. If the other supports already overlap, disjointness is impossible for either choice. Otherwise the new support must avoid their union, whose avoidance probability can only increase. Replacing the supports one at a time proves $\Pi_s\ge B_s$. This argument also applies when each site has its own downward-closed family of allowed sets of replica indices. With all other replicas fixed, a remaining replica need only avoid the sites where its own disagreement would violate the rule. Its steps may even differ from those of the other replicas.

Under the collision law the empty disagreement support has probability $2^{-a}/c$. Force the first $j$ supports to be empty. The remaining supports are disjoint with probability at least $B_{s-j}$, using $B_0=1$. Dividing by $B_s$ gives the left side of (1) after taking logarithms. For the upper bound, in the original independent experiments the simultaneous event of disjointness and $s$ endpoint equalities has probability at most $B_s$. Conditioning divides by $c^s$.

The normalized statistic $T_s=(as)^{-1}\ln(\Pi_s/B_s)$ therefore recovers $\gamma$ within $\ln(s+1)/s$ at every finite width, by taking $j=s$. This additive error is attained on the original prime lists for $x=2$. At every odd prime $p$ its order is at least $\lceil\log_2p\rceil$, since $p\mid2^{\mathrm{ord}_p(2)}-1$. Its binary sums at the original double-logarithmic width are distinct, so $c=2^{-a}$ and $\Pi_s=1$.

For the claimed selection bound, the lexicographically first words representing the endpoints form a set of VC dimension at most $D$. On a shattered set, two patterns of equal sum would allow a lexicographically earlier replacement in the representative containing the later pattern. The Sauer–Shelah bound gives $`|\mathrm{supp}\,\mu|\le\sum_{i=0}^D\binom ai`$. Together with $`c\ge1/|\mathrm{supp}\,\mu|`$ this proves $D/a\ge h^{-1}(\gamma)$, also when $D>a/2$. Conversely, condition on all bits outside a dissociated set of $D$ sites. Every endpoint then has probability at most $2^{-D}$, which also bounds $c$. [Binary representatives and the extraction inequality](decoding-a-binary-power-cube-from-its-real-relation-space.md#reading-one-sign-from-a-suffix)

## Comparing one collision with several other pairs

A second test lets the last $s-1$ disagreement supports overlap freely. Ask only that their union miss the first support. At any site where the first pair differs, all the others must agree. Thus without conditioning the probability is $`B_s^*=((1+2^{1-s})/2)^a`$.

First condition just the distinguished pair on an endpoint collision and leave the other pairs independent and unconditioned. If its disagreement support is $U$, the conditional probability the other supports avoid it is $2^{-(s-1)|U|}$. Write $`P_s^*`$ for the average of this quantity in the distinguished collision law. The exact finite-width bounds are

```math
 \gamma-\ln(1+2^{1-s})\le \frac1a\ln\frac{P_s^*}{B_s^*}\le\gamma.
```

For the lower bound, the distinguished pair agrees identically with conditional probability $2^{-a}/c$. For the upper bound, requiring an endpoint collision together with disjointness has probability at most the unconditioned disjointness probability. The ratio is at least one by the avoidance inequality as well. Thus one collision and $s-1$ fair pairs recover the collision exponent to an additive error that decreases exponentially in $s$. The dissociated prime lists for $x=2$ attain the error exactly.

If all $s$ pairs are conditioned on endpoint collisions, the logarithm of the probability ratio divided by $a$ still has the same lower bound. Its upper bound is $s\gamma$. Indeed the empty distinguished support suffices regardless of the other collisions. Thus if $D/a\ge\delta$, it is enough to take $s=1+\lceil\log_2(2/(\delta\ln2))\rceil$ for this event to have probability at least $`B_s^*\exp(a\delta\ln2/2)`$. Conversely any exponential enhancement at fixed $s$ bounds $D/a$ from below by (the entropy inverse of) the enhancement exponent divided by $s$.

## The sharp threshold among rules on overlaps

Fix a downward-closed family $\mathcal A$ of allowed subsets of the $s$ replica indices, containing every singleton. Use the same rule at every site, and put $`\mathcal A_J=\{I\in\mathcal A:I\subseteq J\}`$ for $J\subseteq[s]$. For this rule the unconditioned baseline is $(|\mathcal A|/2^s)^a$. Forcing the supports outside $J$ to be empty and applying avoidance on $J$ shows that the logarithm of the all-conditioned probability divided by its baseline, per site, is at least

```math
 L_{\mathcal A}(\gamma)=\max_{J\subseteq[s]}
 \left[(s-|J|)\gamma+\ln\frac{|\mathcal A_J|}{|\mathcal A|}\right].
```

This bound is attained in the limit at every fixed $0<g<\ln2$ by lists of distinct nonzero steps in prime cyclic groups with $\gamma\to g$. Choose primes with $\ln p_a/a\to g$ and sample the $a$ steps independently and uniformly in $\mathbb F_{p_a}$. Then $c\ge1/p_a$ and $\mathbb E c=2^{-a}+(1-2^{-a})/p_a$, because every nonzero signed difference imposes one uniform linear equation on the steps.

Let $J_{\mathcal A}$ be the probability of all $s$ endpoint collisions conditioned on the overlap rule, for initially unconditioned word pairs. The probability enhancement under the collision law is $J_{\mathcal A}/c^s$ by Bayes' formula. Given the overlap rule, the signed columns at different sites are independent. A signed column $`v\in\{0,\pm1\}^s`$ is allowed precisely if its support is in $\mathcal A$, and then has probability $2^{-|\mathrm{supp}(v)|}/|\mathcal A|$. Denote this probability law by $\nu$. Given the columns, the $s$ collision conditions on the uniform random steps hold with probability $p_a^{-t}$, where $t$ is the rank of the column matrix. For all sufficiently large primes this rank is the rational rank, since the finite alphabet of columns has uniformly bounded minors for fixed $s$.

There are only finitely many rational spans $V$ of subsets of that alphabet. The probability the sampled columns span a given $V$ is at most $\nu(V)^a$. Choose $t=\dim V$ pivot coordinates $J$ so projection to $J$ is injective on $V$. Erasing the other coordinates preserves admissibility and can only increase an individual signed column's weight. Summing over the injective images shows $\nu(V)\le|\mathcal A_J|/|\mathcal A|$. Therefore

```math
 \mathbb E J_{\mathcal A}\le \sum_V
        p_a^{-\dim V}\bigl(|\mathcal A_{J(V)}|/|\mathcal A|\bigr)^a .
```

Markov's inequality with factor $e^{\sqrt a}$ bounds $c$ and $J_{\mathcal A}$ simultaneously by that factor times their expectations with probability tending to one. Consequently $\gamma\to g$, and the normalized log enhancement has upper limit at most $L_{\mathcal A}(g)$. The deterministic lower bound supplies equality. With probability tending to one the steps are distinct and nonzero because the failure probability is $O(a^2/p_a)$. This also gives simultaneous sharpness for every fixed finite collection of rules. These constructions use random steps. The uniform selection problem asks about geometric steps at the specified prime width.

For pairwise disjointness $|\mathcal A_J|=|J|+1$, recovering (1). For an arbitrary allowed family, put $j=s-|J|>0$. The omitted singleton sets give $|\mathcal A|\ge|\mathcal A_J|+j$ and $|\mathcal A_J|\le 2^{s-j}$. Thus

```math
 \frac{|\mathcal A|}{|\mathcal A_J|}\ge 1+j2^{j-s}
 \ge (1+2^{1-s})^j ,
```

using $(1+x)^j\le1+j2^{j-1}x$ on $0\le x\le1$. Hence $L_{\mathcal A}(g)=0$ for every such rule whenever $g\le\ln(1+2^{1-s})$. Above this threshold the rule that the distinguished support miss all the others guarantees a positive enhancement, as its empty-support bound shows. This is the exact detection threshold over arbitrary prime cyclic lists for tests using $s$ collisions and a local rule on overlaps.

## An exact count on the original prime list

Let $z_j$ count the signed returns on $j$ distinct sites, including $z_0=1$, and put $Z(v)=\sum_j z_j v^j$. Each signing on $j$ sites comes from $2^{a-j}$ ordered word pairs. Consequently $c=2^{-a}Z(1/2)$. For the distinguished conditioned pair and $s-1$ unconditioned pairs, put $t=2^{1-s}$. The enhancement over the unconditioned overlap probability is exactly

```math
                \frac{Z(t/2)}{c(1+t)^a}.
```

For example, take the Mersenne prime $p=2^{521}-1$ and the root $x=(1+5^{(p+1)/4})/2$ in its prime field. It satisfies $x^2=x+1$, and its multiplicative order meets the input cutoff of $521$. At the original width $a=9$ the collision probability is $283/32768$. For $s=3$ the enhancement is $8848835072/552734375$. The largest dissociated mask has five sites, attained by positions $0,1,3,5,7$.

The program accepts a prime and multiplier in decimal, checks the primality and order condition, and reports the probabilities as rational numbers. It joins signed words on two halves at opposite residues to enumerate the returns. A subset recursion finds which supports are inclusion-minimal and gives a largest dissociated mask. With the option `--arc-keep 1`, the rotation-arc computation independently gives the same lower bound of five on this input, selecting $0,2,4,6,8$. A rational probability between zero and one requests thinning and deterministic selection at that probability. [Exact original-list calculator](count_original_disagreement_supports.py)
