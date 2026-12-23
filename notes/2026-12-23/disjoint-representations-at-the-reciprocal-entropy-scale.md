# Disjoint representations at the reciprocal entropy scale

## One signed list for every request

Let $x$ be a nonzero element of a prime field. Write $`A_m`$ for the ordinary subset sums of $1,x,\ldots,x^{m-1}$, and use **bits** for entropy in this note. Let

~~~math
 s=\frac1m\mathsf H_2\left(\sum_{j=0}^{m-1} B_j x^j\right)
                       \le \frac{\log_2|A_m|}m
~~~

for independent fair bits $`B_j`$. Here $`\mathsf H_2`$ denotes Shannon entropy to base two. One may use either the entropy rate on this finite block or any larger value for $s$.

Take a finite interval $F$ of positions. Let $I$ be any nonempty set of positions in $F$ at distance at least $m-1$ from both ends. Give every power in $F$ an independent fair sign $`\sigma_j`$.

**Theorem.** Fix $`0<\delta<1`$ and suppose $`s>0`$. Put

~~~math
                 \eta=\sqrt2\exp\left(-\frac{\delta^2}{4s}\right).
~~~

With probability at least $1-\eta$ there is a set $G\subseteq I$ of size at least $`(1-\eta)|I|`$ with the following simultaneous property. After seeing the signs and $G$, delete any $b$ sites and request any list of $r\ge1$ targets $\pm x^i$ with $i\in G$, allowing repeated targets and either sign. Whenever

~~~math
                  \boxed{\displaystyle (b+r)s\le 1-\delta,}           \tag{1}
~~~

there are pairwise disjoint subsets of the remaining signed powers giving the requested sums. A representation of $\pm x^i$ must omit $i$ itself. One can forbid the entire set of requested positions by including it among the deletions.

For example, given an ordinary word with bits $`(1+\sigma_j)/2`$, one can prescribe the values on any $r$ good positions while preserving its sum and freezing any $l$ other positions if $`(2r+l)s\le 1-\delta`$. Delete the prescribed and frozen positions and request $`-\sigma_i x^i`$ for every prescribed bit needing a flip. Flip these bits and all bits of the disjoint witnesses. The change in the total is zero.

The theorem is finite. It needs no order restriction or algebraic lift. In particular one can use an $m$-position target interval and the $3m-2$ positions consisting of that interval and its two margins. Taking $\delta=s^{1/4}$ when $s\to0$ gives a total budget $(1-o(1))/s$ and exceptional fractions at most $\exp(-c/\sqrt s)$ for an absolute $c>0$. With the algebraic transfer at the end, the original $N$ positions suffice in the test for uniform growth.

## The cost of a target

For any fixed signing and target $u$, let $\mathcal F$ be the increasing family of sets of positions containing a subset with signed sum $u$. A forbidden site can just be ignored. Define its cost by

~~~math
          T(\mathcal F)=\int_0^1 g(q)\,dq,\qquad
          g(q)=\Pr(J_q\notin\mathcal F)
~~~

where $`J_q`$ includes each position independently with probability $q$. This is the probability that the positions before a marker in a uniform permutation with one additional marker fail the request. Give all positions and the marker independent uniform times in $[0,1]$ and condition on the time of the marker.

By the [permutation matching lemma](matching-by-moving-the-initial-blocks-of-a-permutation.md), any list of families of costs at most $d$ admits disjoint witnesses after any $b$ deletions if $`(r+b)d<1`$. In brief, the cost for disjoint occurrence is subadditive. If the prefix before the marker meets the first request, move its shortest successful initial block to immediately after the marker. The move can be inverted by parsing the first success there. Thus failure to fulfill the whole list injects, according to the first step, into failure for the first request or failure for the remaining list. Also deleting $b$ positions increases a cost $d$ to at most $d/(1-bd)$ for $`bd<1`$, as proved in the lemma.

For each $i$ consider the two requests $\pm x^i$, both ignoring $i$. We show that the expected cost is at most $s$, and that reaching $s/(1-\delta)$ is exponentially unlikely in $\delta^2/s$. The two requests need not be independent.

## The mean bound by random order

First take any list of weights $`a_j`$ in an abelian group and target $`a_i`$. For a set $J$ omitting $i$ let $`Z_J=\sum_{j\in J} B_j a_j`$. Averaged over the signs on $J$, failure to represent $`a_i`$ is exactly the probability that $`Z_J-a_i`$ is outside the support of $`Z_J`$. Indeed the signed sums are $`Z_J-\mathop{\mathrm{supp}} Z_J`$ when the positive signs indicate the chosen bits.

As in the [forcing calculation (5)](when-a-subset-sum-still-forces-a-bit-after-random-flips.md#the-forcing-event), this probability equals the probability that $`Z_J+B_i a_i`$ determines the value of bit $i$. The two conditional forcing probabilities are equal by complementation. In bits, the probability is at most

~~~math
       \mathsf I_2(B_i;Z_J+B_i a_i)
                   =\mathsf H_2(Z_{J\cup\{i\}})-\mathsf H_2(Z_J).
~~~

The same bound holds for target $`-a_i`$ by sign symmetry. Take a uniform permutation of all the sites and use the predecessors of $i$ as $J$. Its law is the marker law. Summing the entropy increments along the order telescopes. For the costs $`T_i^\pm`$ on the list, this proves

~~~math
            \sum_i\mathbb E_\sigma T_i^+
             =\sum_i\mathbb E_\sigma T_i^-
                 \le\mathsf H_2(Z_{\rm all}).                        \tag{2}
~~~

For $i\in I$ in the theorem, take each of the $m$ consecutive blocks of length $m$ containing $i$. The cost on the full list is bounded by that on any of the blocks. By scaling by a power of $x$, the expected block costs are those at the $m$ possible target positions in the reference block. Their average is at most $s$ by (2). Thus $`\mathbb E_\sigma T_i^\pm\le s`$ for **each** such $i$.

## Concentration of the reciprocal cost

Fix one request. Write $d$ for its cost at a random signing, $`d_j`$ for its cost after deleting position $j$, and

~~~math
                   Z=1/d,\qquad Z_j=1/d_j .
~~~

For a nonzero target the empty set fails, so $`1\le Z\le |F|+1`$. Crucially $`Z_j`$ does not use the sign at $j$. At every fixed signing,

~~~math
           \boxed{\displaystyle
             0\le Z-Z_j\le1,\qquad \sum_j(Z-Z_j)\le Z .}             \tag{3}
~~~

The single-site inequality is the [deletion estimate (7)](matching-by-moving-the-initial-blocks-of-a-permutation.md#arbitrary-deletions). For the sum use the failure probability $g(q)$ of this fixed family and its counterpart $`g_j(q)`$ after deletion. Differentiate the multilinear expectation in the individual retention probabilities along their diagonal. For site $j$ the contribution is the difference between forcing $j$ present and forcing it absent. Consequently

~~~math
     \sum_j(g_j(q)-g(q))=-qg'(q),\qquad
     \sum_j(d_j-d)=d-g(1)\le d.
~~~

Since $`Z-Z_j=(d_j-d)/(d d_j)\le(d_j-d)/d^2`$, this proves (3).

Here is the lower-tail argument in full. For $W\ge0$ put $`\mathop{\mathrm{Ent}}(W)=\mathbb E[W\ln W]-\mathbb E W\ln\mathbb E W`$. On the sign cube, $`\mathop{\mathrm{Ent}}(W)\le\sum_j\mathbb E\mathop{\mathrm{Ent}}_j(W)`$, with the inner entropy over the sign at $j$ alone. Indeed normalize $W$ to have mean one and use it as a probability density. The relative entropy against the product law is a sum by the chain rule, and conditioning on all other signs instead of just earlier ones can only increase each conditional relative entropy in expectation.

Take $\lambda>0$, $W=e^{-\lambda Z}$ and $L(\lambda)=\ln\mathbb E W$. Bound the conditional entropy by $`\mathbb E_j[W\ln(W/c)-W+c]`$ with $`c=e^{-\lambda Z_j}`$, since this expression is minimized at the conditional mean. With $`a_j=Z-Z_j`$, this is

~~~math
     \mathbb E_j\big[W(e^{\lambda a_j}-1-\lambda a_j)\big]
          \le (e^\lambda-1-\lambda)\mathbb E_j[W a_j]
~~~

by convexity on $[0,1]$. Sum and divide by $\mathbb E W$. By (3),

~~~math
       \lambda L'(\lambda)-L(\lambda)
             \le -(e^\lambda-1-\lambda)L'(\lambda).
~~~

Thus $L(\lambda)/(1-e^{-\lambda})$ is nonincreasing, with initial limit $-\mathbb E Z$. Jensen and the mean cost bound give $\mathbb E Z\ge1/\mathbb E d\ge1/s$. Taking $\lambda=-\ln(1-\delta)$ in the exponential Markov inequality proves

~~~math
    \boxed{\displaystyle
       \Pr\left(Z\le\frac{1-\delta}{s}\right)
          \le \exp\left(-\frac{\delta+(1-\delta)\ln(1-\delta)}s\right)
          \le \exp\left(-\frac{\delta^2}{2s}\right).}                \tag{4}
~~~

The expected fraction of positions in $I$ where either demand fails this lower bound for $Z$ is at most $\eta^2$. By Markov, except with probability at most $\eta$ the fraction is at most $\eta$. Keep the remaining set $G$. Every cost on it is strictly less than $s/(1-\delta)$. After deleting $b$ positions every reciprocal cost still exceeds $(1-\delta)/s-b$, at least $r$ under (1). Thus the sum of the $r$ costs is strictly below one. This proves the theorem.

## Lower bounds for the original subset count

Two estimates hold on the original list of $N$ nonzero weights in **any** abelian group. Write $A$ for its distinct subset sums. Choose a uniformly random target position $i$ and independent uniform signs on the other positions. Let $R$ be the maximum number of disjoint subsets of the signed list off $i$ each summing to $`a_i`$. Also order the other positions uniformly at random. Read the shortest initial block in which some subset sums to $`a_i`$, discard this entire block, and repeat on the remaining list. Stop when the remaining positions cannot supply a witness. Let $L$ denote the number of blocks obtained. Then for every integer $r\ge1$,

~~~math
       \boxed{\displaystyle
       \frac{\log_2|A|}{N}\ \ge
        \ \frac{\mathsf H_2(Z_{\rm all})}{N}\ \ge
       \ \max\left\{ \mathbb E\frac1{1+R},
                        \ \frac{\Pr(L\lt r)}r\right\}.}                 \tag{5}
~~~

For the first term use [the one-family estimate (2)](matching-by-moving-the-initial-blocks-of-a-permutation.md#one-cost-for-a-family-of-subsets) in (2) here. For the second, insert a uniform marker into the random order. Failure to obtain $r$ blocks on the full order implies failure on the prefix before the marker. The [block-moving injection](matching-by-moving-the-initial-blocks-of-a-permutation.md#moving-the-greedy-blocks) applies on the latter event without any hypothesis on the maximum matching. For each of the $r$ possible numbers of completed blocks, the resulting prefix misses the request. The conditional probability of fewer than $r$ blocks is therefore at most $`r T_i^+`$. Average and apply (2). More generally, conditional on the signs, the probability that the greedy procedure fails to finish any prescribed ordered list of requests is at most the sum of their costs.

In particular, a fixed positive probability of stopping before a fixed number of blocks would give exponential growth directly. The bound concerns subsets of the ordinary powers on the left, although the experiment uses signs.

## A sufficient test on exactly the original positions

Fix $`0<\epsilon<1/2`$ and one integer $k\ge 10^5/\epsilon^2$. At an $N$-bit prime take $x$ of order at least $N$ and use exactly the positions $`F=\{0,\ldots,N-1\}`$. Consider just the range

~~~math
                             2^N\le |A_N|^k\le4^N .
~~~

Choose a single target $i$ in the middle half and take $`R_i`$ to be the maximum number of disjoint representations of $x^i$ by subsets of the other powers signed independently and uniformly. A sufficient open inequality is

~~~math
             \boxed{\Pr\big(R_i<\lfloor(1-\epsilon)k\rfloor\big)
                               \ge e^{-\epsilon^2 k/10}.}            \tag{6}
~~~

We need some $i$ at every such input, allowing an $o(1)$ fraction of exceptional primes at arbitrarily large bit lengths. This would give every nontorsion algebraic unit log measure greater than $\epsilon(\ln2)/(16k)$, hence uniform exponential growth. Conversely uniform growth empties the range at every sufficiently large fixed $k$.

Indeed suppose a unit violates this log measure bound. As in the [source construction](comparing-the-multiplicities-of-two-uniformly-chosen-subsets.md#choosing-a-source-in-the-band), first take relative norms to avoid all future degree drops, then take the first power reaching $(1+\epsilon/16)(\ln2)/k$. Its log measure $H$ satisfies

~~~math
       (1+\epsilon/16)(\ln2)/k\le H\le (1+\epsilon/8)(\ln2)/k .
~~~

The [small entropy deficit bound](an-abel-inequality-for-the-degrees-of-the-predictions.md#the-effect-of-a-fraction-of-an-extra-word) at zero duplication and $r=\lfloor 1/(2H)\rfloor$ gives a limiting entropy in nats at least $H-6H/(e^{1/H}-1)>(\ln2)/k$. Here $`H<1/100`$, $\pi^2r e^{-2rH}\ge1/H$, $2/r\le6H$ and $`6/(e^{1/H}-1)<\epsilon/32`$ in the stated range. The [norm bound and prime count](comparing-the-multiplicities-of-two-uniformly-chosen-subsets.md#preserving-the-whole-experiment-at-a-prime) give a positive fraction of primes at every sufficiently large bit length with a root satisfying the order and size restrictions, preserving every binary equality of length $N$.

At such roots take $m=\lfloor N/4\rfloor$. The embedding count on that fixed unit gives

~~~math
          \frac{\log_2|A_m|}m\le H/\ln2+o(1)
                                 \le (1+\epsilon/4)/k
~~~

eventually. Use $s=(1+\epsilon/4)/k$ and $\delta=\epsilon/2$. All middle positions have the required margins and $`(1-\epsilon)ks<1-\delta`$. Thus (4) and the matching lemma bound the probability in (6), for **every** middle position, by

~~~math
         \exp\left(-\frac{\epsilon^2 k}{8(1+\epsilon/4)}\right)
                              < e^{-\epsilon^2 k/10}.
~~~

This contradicts (6). In fact the full simultaneous conclusion (1) holds, with $b+r\le\lfloor(1-\epsilon)k\rfloor$ and $\eta\le\sqrt2 e^{-\epsilon^2 k/18}$.

This test asks that a large collection of disjoint representations fail to exist. The earlier [single missing power event](when-a-subset-sum-still-forces-a-bit-after-random-flips.md#the-forcing-event) would require no representation at all. We do not have the lower bound (6) on failure, or a uniform positive lower bound for either statistic in (5) for geometric progressions.
