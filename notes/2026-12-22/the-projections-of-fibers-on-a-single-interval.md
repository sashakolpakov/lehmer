# The projections of fibers on a single interval

At a [rational first crossing](a-rational-first-crossing-for-the-two-tail-counts.md#the-integer-test), take any one interval of length at most a fixed multiple of the mean spacing of the sampled positions, away from the two ends. There is a common set of exterior positions, of density tending to zero, on which **every** change of the bits of the interval can be matched with loss tending to zero. One may count either distinct sums or binary choices for the matching. In the latter version the exterior uses asymptotically the minimum number of independent bits needed for its entropy.

Consequently even one missing signed word at this scale would suffice as an obstruction. We give a weaker requirement using only a positive fraction of unmatched choices. The proof uses the entropy of the sum at a single sample size. It needs no tail or inverse moment estimates on the samples of size $2m$.

## The finite counting argument

For weights in an abelian group and a finite set of positions $F$, write $`\Sigma_A`$ for the binary sums on $A\subseteq F$ and $`Y_A=|\Sigma_A|`$. The fiber at $z$ consists of the words with sum $z$. For $I\subseteq F$ and a binary pattern $b$ on $I$, write $[b]$ for its sum and put

~~~math
 \kappa_F(I)=\min_\lambda\max_z
        \sum_b\lambda(b)\mathbf1_{\{z-[b]\in\Sigma_{F\setminus I}\}},
~~~

where $\lambda$ ranges over probability laws on the patterns. Thus the maximizing fiber is tested by the mass of its projection on $I$. By finite minimax the same value is the maximum over distributions of a fiber of the minimum probability that any one prescribed pattern occurs in its projection.

For disjoint sets $`I_1,\ldots,I_J`$ in $F$ and any $A\subseteq F$,

~~~math
   \boxed{\displaystyle
     Y_A\le Y_F\prod_{j:\ A\cap I_j=\varnothing}\kappa_F(I_j).}       \tag{1}
~~~

Indeed sample independently one pattern with minimizing law on each missed set and one uniform **distinct sum** on $A$. If the total is $z$, each pattern is in the corresponding projection of the fiber at $z$. Given the patterns the remaining sum is unique. Thus the probability of $z$ is at most the product in (1) divided by $`Y_A`$. Sum over $z$.

In particular for a uniform $a$-set $A$, writing $`L=|F|`$,

~~~math
 \ln Y_F-\mathbb E\ln Y_A\ge
     \sum_{j=1}^J
       \frac{\binom{L-|I_j|}a}{\binom La}
                         \ln(1/\kappa_F(I_j)).                       \tag{2}
~~~

If one difference of two patterns on $I$ is absent from $`\Sigma_{F\setminus I}-\Sigma_{F\setminus I}`$, give the two patterns equal mass. No fiber projects onto both and $`\kappa_F(I)\le1/2`$.

For powers of a nonzero field element, a finite version needs no collision hypothesis. Put $I=[0,w)$, $J=\lfloor W/w\rfloor$ and $E=[-W,W)$. Then

~~~math
          Y_{[0,W)}\ge\kappa_E(I)^{-J}.
~~~

Indeed use (1) with the empty seed and the first $J$ consecutive blocks of width $w$. After moving each block back to $I$ by rescaling the sums, the available positions are contained in $E$. Adding exterior positions can only increase the value of $\kappa$. Thus even one missing signed sum with this enlarged exterior yields $2^J$ distinct sums. In particular a bound $`\kappa_E(I)\le 1-\epsilon`$ at any fixed width $w$, uniformly at all large eligible inputs for a fixed $\epsilon>0$, would prove uniform exponential growth directly.

## Matching with a common sparse exterior

Here is a stronger construction. Use natural logs for entropy. For a probability law $\mu$ on the group write

~~~math
 d_u(\mu)=\tfrac12\sum_z|\mu(z)-\mu(z-u)|.
~~~

Fix a seed $A\subseteq F$. Use independent fair bits on $A$, let $`\mu_A`$ be the sum law, and put $`G=\ln Y_F-\mathsf H(\mu_A)`$. Take any family of disjoint nonempty sets $`I_j`$ missed by $A$. Choose $`0<\epsilon<1`$. We may activate at most

~~~math
                           16G/\epsilon^2                            \tag{3}
~~~

of the sets, with one extra fair bit on each activated set choosing between the empty pattern and one fixed pattern there. All these bits are independent of one another and of the seed bits. Write $\mu$ for the final sum law, $S$ for its support and $`U_S`$ for the uniform law on $S$. On **every** unactivated set $`I_j`$ we have simultaneously

~~~math
 \boxed{\displaystyle
     \max_{u\in\Sigma_{I_j}-\Sigma_{I_j}}
                 \max\{d_u(\mu),d_u(U_S)\}\le\epsilon.}             \tag{4}
~~~

To prove this, if (4) fails, by the triangle inequality there is a pattern sum $`v\in\Sigma_{I_j}`$ with $`d_v>\epsilon/2`$ for at least one of the current laws. Activate that pattern. The support changes from $S$ to $S\cup(S+v)$ and so the gain in log support is $`\ln(1+d_v(U_S))`$. The entropy gain is the mean of the two relative entropies of $\mu$ and its translate by $v$ from their equal mixture. It is at least $`d_v(\mu)^2/2`$ by Pinsker's inequality. Both gains are nonnegative and their sum is at least $\epsilon^2/8$. The sum of entropy and log support starts at least at $`2\mathsf H(\mu_A)`$ and never exceeds $`2\ln Y_F`$. This proves (3) and (4).

Each law in (4) gives a concrete distribution of fibers. Draw $z$ with that law. For any prescribed pattern $b$ on one unactivated set, the probability that $z-[b]\in S$ is at least $1-\epsilon$, by (4) with $u=[b]$. Simultaneously prescribing a list of $r$ alternative patterns on the set costs at most $r\epsilon$ in the probability that the fiber projects onto all of them. There is no assertion of a full projection from one fiber when the list is unbounded. For $`U_S`$ we match distinct readings on two copies of $S$. For $\mu$ we match equiprobable inputs of the independent bits on two copies. In either case the maximum fraction that can be paired injectively at displacement $u$ is $`\sum_z\min(\mu'(z),\mu'(z-u))`$ for the relevant law $\mu'$.

## At the first crossing

Let $`m=\lfloor\log_2 n\rfloor`$, $\alpha=626/625$, $`2Dm<W\le4Dm`$ and suppose

~~~math
              2^{\alpha m}\le Y_{[0,W)}<2^{\alpha m+1}.             \tag{5}
~~~

Take the weights $x^i$ at an $n$-bit prime with $x$ of order at least $n$ and a binary collision on the first $\lfloor\sqrt m\rfloor$ positions. In particular (5) holds at each non-skipped first crossing with this short collision. All little-oh statements below are uniform as $D$ tends to infinity followed, for each fixed $D$, by sufficiently large $n$. Equivalently one can test them by taking $D\to\infty$ and choosing arbitrarily large bit lengths separately at each $D$.

Fix $C>0$ and $`0<\eta<1/2`$. Choose any nonempty set of positions $I$ with

~~~math
      I\subseteq [\eta W,(1-\eta)W),\qquad
                        |I-I|\le C W/m,                             \tag{6}
~~~

where the differences of indices are in the integers. This includes all interior intervals of length at most $C W/(2m)$.

**Theorem.** There is an exterior $B\subseteq[0,W)\setminus I$ of size $o(W)$ and a collection of pairwise disjoint nonempty subsets of $B$, each used as a single binary choice between taking all of it or none. There are $\alpha m+o(m)$ independent bits. All but $o(m)$ are on singletons. Each remaining subset lies in a translate of $I$. With $S$ the distinct sums of these choices and $\mu$ their independent fair sum law,

~~~math
 \begin{gathered}
  \mathsf H(\mu)=\alpha m\ln2+o(m),\qquad
                  \ln |S|=\alpha m\ln2+o(m),
  \\ \boxed{\displaystyle
    \max_{u\in\Sigma_I-\Sigma_I}\max\{d_u(\mu),d_u(U_S)\}=o(1).}    \tag{7}
 \end{gathered}
~~~

In particular $`\kappa_{[0,W)}(I)=1-o(1)`$ even if only the indicated exterior choices are allowed in the completions. Every signed sum on $I$ is a signed sum on $B$. For an interval $I$ the same exterior works for all its subintervals.

### The seed

We first record why a random critical sample has the entropy needed in (3). Follow any diagonal in the stated order of limits, taking $m\ge D$. By the [short collision transfer](two-harmonic-means-and-the-bias-of-one-extra-position.md#upper-bound-including-the-endpoint) all binary equalities on $[0,W)$ agree with those at a nontorsion unit of degree $d\le\sqrt m$ and log measure $H$. The same proof works up to $4Dm$ since $W\ln W=o(n)$. We have $d\ln(6W)=o(m)$. We claim

~~~math
                              WH\sim\alpha m\ln2 .                  \tag{8}
~~~

In fact $`\ln Y_{[0,W)}/W\to0`$. By the [fixed cutoff estimate](../2026-12-19/a-single-collision-or-bounded-expansion-at-one-fixed-stride.md#the-exact-cost-of-the-fixed-cutoff), once this rate is below $(\ln2)/68$ the log measure is below $\tfrac12\ln(49/48)$ and $`WH\le\ln Y_{[0,W)}`$. The embedding bound gives the opposite inequality up to $d\ln(6W)$. Thus (5) implies (8), $H\to0$ and $d\ln W=o(WH)$.

Take a shorter interval $F=[0,L)$ with $W/2\le L\le W$, and choose $A$ uniformly of size $a=\lceil\alpha mL/W\rceil$ there. The [full random subset law (1)](../2026-12-19/the-full-random-subset-and-fractional-moment-laws.md#statement) and (8) give, in probability,

~~~math
          \mathsf H(\mu_A)=LH+o(m),\qquad
                \ln Y_F-\mathsf H(\mu_A)=o(m).                      \tag{9}
~~~

Indeed $\min(a\ln2,LH)=LH+o(m)$, and the embedding bound applies to $F$. The estimate holds for every sequence of such widths, hence uniformly in $L$.

### Putting the seed outside the prescribed set

Fix $`0<\delta<\eta`$ and take $L=W-\lfloor\delta W\rfloor$. All $I-t$ with $0\le t\le W-L$ lie in $F$. We may select at least $`(W-L+1)/|I-I|`$ disjoint translates by greedy packing, since each selected shift forbids at most $`|I-I|`$ shifts. This gives at least $\delta m/C$ sets before sampling.

A given one is missed by $A$ with probability

~~~math
       \prod_{j=0}^{a-1}\left(1-\frac{|I|}{L-j}\right)
                                  \ge \exp(-O_C(1)),
~~~

since $`|I|\le|I-I|\le C W/m`$ and $a=O(m)=o(W)$. The indicators of missing disjoint sets have nonpositive pairwise covariances. In fact after conditioning on missing the first we sample in a smaller population with the second set intact. Thus the variance of the number missed is at most its mean. With probability tending to one at least a positive constant times $m$ sets are missed, for each fixed $C,\delta$. Choose a seed with this property and (9).

Use the construction (3) on the missed translates, with $\epsilon\to0$ sufficiently slowly that $G/\epsilon^2=o(m)$. The activated sets use at most $`o(m)\,C W/m=o(W)`$ positions in total. There is an unactivated translate $I-t$. Move the seed and all activated patterns forward by $t$. This stays in $[0,W)$ and avoids $I$. Multiplication by $x^t$ preserves all entropies and matching fractions and moves the displacements in (4) to those in (7).

At fixed $\delta$ the number of bits and the entropy in bits are both $(1-\delta)\alpha m+o(m)$, by (9) and the bound on the number activated. Now let $\delta$ decrease to zero sufficiently slowly. Equivalently, for any fixed tolerance on the two normalized sizes choose $\delta$ first, then take $D$ and the bit lengths sufficiently large. This proves (7), including uniformity in (6), since the estimates for a prescribed set depend only on $C,\eta$ and the chosen tolerances.

## A sufficient obstruction using just one interval

Fix $C>0$ and $`0<\eta<1/2`$. At each crossing with the short collision, the following test would suffice. Find one interval satisfying (6) and one positive constant $`\epsilon<1`$, independent of the input, such that **every** collection of disjoint nonempty exterior subsets using at most $\epsilon W$ positions and at most $(\alpha+\epsilon)m$ bits fails the following inequality for at least one signed sum $u$ on the interval,

~~~math
                        |S\cap(S+u)|\ge(1-\epsilon)|S| .
~~~

Here $S$ is formed by deciding for each exterior subset whether to take all its positions or none. One may also restrict to collections with at most $\epsilon m$ subsets of size greater than one, each of these contained in a translate of $I$. The displacement may depend on the exterior collection. It suffices to find such obstructions at all non-skipped restricted inputs for arbitrarily large fixed $D$ and infinitely many bit lengths for each of them. Indeed (7) would exclude all those crossings eventually, giving the [rational first crossing test](a-rational-first-crossing-for-the-two-tail-counts.md#the-integer-test) on the permitted restriction. A single missing signed sum even with the full exterior would be a special case. Establishing the obstruction uniformly remains open.
