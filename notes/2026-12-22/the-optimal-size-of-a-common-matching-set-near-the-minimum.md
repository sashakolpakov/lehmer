# The optimal size of a common matching set near the minimum

Take $n$-bit primes $p$ and $x$ of order at least $n$. Let $F=[0,n)\cap\mathbb Z$, let $Y$ be the binary sums of $`(x^i)_{i\in F}`$, and set

```math
      S=\ln|Y|,\quad s=S/n,\quad T=\ln(1/s),\quad b=S/\ln2.
```

Let $`h_n`$ be the least positive log Mahler measure of an algebraic unit of degree at most $n$. Use sequences satisfying

```math
                     s\to0,\qquad s/h_n\to1 .                       \tag{1}
```

If uniform growth fails, these include every minimizing pair at $n=2^j$ outside a set of indices of density zero by the [ordinary minimum estimates](../2026-12-21/one-random-set-of-powers-for-all-ideal-quotients.md#at-a-single-prime).

Use the [matching experiment](a-common-set-of-positions-for-matching-every-power.md#the-finite-matching-experiment). Choose $M\subseteq F$. For a target $i$ delete $i$ and independently retain the other positions of $M$ with probability $1/q$, giving $A$. Let $`d_i(A)`$ be the unmatched fraction of subsets under translation by $x^i$. Thus $`d_i`$ is the total variation distance between the law of the sum of fair bits on $A$ and its translate. The choice of $M$ is made before seeing the target or the sample.

## Sharp size under random deletions

Suppose $q$ is an integer, $q\ge T$ and $qs\to0$. There exists a **single** $M$ such that

```math
 \boxed{\displaystyle
       |M|=(1+o(1))qb,\qquad
             \max_{i\in F}\mathbb E d_i(A)=o(1) .}                   \tag{2}
```

Every choice with the second property satisfies $`|M|\ge(1-o(1))qb`$. The minimum expected number of retained positions is therefore asymptotic to $`\log_2|Y|`$. This conclusion holds even when $q$ grows as slowly as $\lceil\ln(1/s)\rceil$. In particular the initial set can have size $O(S\ln(1/s))=o(n)$.

The condition $qs\to0$ is necessary for the unmatched fraction to vanish uniformly, even allowing $M=F$. In fact the entropy of an endpoint bit revealed by the sum has a precise limit. Use the information $`J_i`$ of the [two entropy estimates](a-common-set-of-positions-for-matching-every-power.md#the-two-entropy-estimates), in nats. For $M=F$ and **any** sequence of $q\ge1$,

```math
          \boxed{\displaystyle
             \mathbb E J_0(A)=\mathbb E J_{n-1}(A)
                        =\min(qs,\ln2)+o(1).}                       \tag{3}
```

If $qs$ stays bounded away from zero, the endpoint unmatched fraction is at least $\min(qs/\ln2,1)-o(1)$ by the upper information bound, also on every smaller set by convolution.

There is a different threshold if a vanishing fraction of the positions at the two ends may be left out of the **targets**. For $q\ge T$ and $`\limsup qs<\ln2`$, some $M$ of size $(1+o(1))qb$ has $`\mathbb E d_i(A)=o(1)`$ uniformly on $[\ell,n-\ell)$ with $\ell=o(n)$. The same lower bound on $`|M|`$ holds. For $\liminf qs>\ln2$ even the lower bound exceeds $n$. We make no assertion of sufficiency at equality.

## Entropy on intervals and the visibility of an endpoint

Write $`f_m(z)`$ for the expected entropy of the fair binary sum on a known random mask of density $z$ in $[0,m)$. Then for $m=\lfloor c n\rfloor+O(1)$, $`0<c\le2`$ fixed, and $z\ge s/\ln2$,

```math
                           f_m(z)=ms+o(S).                           \tag{4}
```

Here and below the errors may depend on fixed tolerances. For clarity, the [lift in the single-prime argument](../2026-12-21/one-random-set-of-powers-for-all-ideal-quotients.md#at-a-single-prime) has log measure $H\le s$ with $H\sim s$ and determinant error $X=o(S)$ at reference width $n$. Apply its [sharp density estimate (4)](../2026-12-21/one-random-set-of-powers-for-all-ideal-quotients.md#the-sharp-density-for-a-typical-mask) with this same reference width, the ideal of index $p$ giving the reading at $x$, and binary digits. The estimate there includes widths below $n$ and $mH\sim cS=o(\ln p)$. It gives the required lower bound with probability tending to one at every fixed tolerance. The deterministic upper bound for the whole native log support there is $mH+O(X+(H+X/(nH))mH)$, so averaging is valid. Changing $m$ by a bounded amount changes entropy by at most a bounded amount.

At density $z=1/q$ the mean endpoint information is $`(f_n(z)-f_{n-1}(z))/z`$ by conditioning on inclusion. This is the same at either end by translation of the interval. The increments in length are nonincreasing since extending at the far end adds independent noise. For $z\ge s/\ln2$, the last increment at length $n$ lies between the average increments from $n$ to $2n$ and from $\lfloor n/2\rfloor$ to $n$. Thus it is $(1+o(1))s$ by (4). For $`z<s/\ln2`$ use monotonicity of information in the noise set and the upper bound $\ln2$. This proves (3).

## The lower bound for an arbitrary set

Take the random $1/q$ sample of $M$, without deleting any site, and add a fresh independent binary reading on a known mask of $F$ of density $s/\ln2$. Given the masks, the resulting entropy averages at least $S-o(S)$ by (4), conditioning further on the first reading. The original entropy averages at most $`|M|(\ln2)/q`$. As in the [necessary size argument](a-common-set-of-positions-for-matching-every-power.md#the-necessary-number-of-positions), the increase averages at most

```math
         \frac{s}{\ln2}\sum_{i\in F} \mathbb E J_i(A)
                         \le s\sum_{i\in F}\mathbb E d_i(A).
```

Here the expectation at each $i$ uses deletion of $i$. This is $o(S)$ even if we omit $o(n)$ targets from the requirement. The lower bound follows.

## A density profile for the random sample

Fix a small slack $\delta>0$ and a target upper bound $\nu>0$ for mean information. Write $`z_*=s/\ln2`$ and $`z=(1+\delta)z_*`$. For $\ell=\lfloor\beta n\rfloor$ with any fixed $`0<\beta<1/4`$, the mean information at density $z$ is $o(1)$ uniformly at every $i\in[\ell,n-\ell)$. Indeed put $m=n-\ell$. The windows of length $m$ starting at $0,\ldots,\ell$ all contain $i$. Deleting the noise outside a window increases the information. Within those windows the offsets of $i$ are distinct, and the sum over all offsets in a window is $`f_m'(z)`$ by differentiation in the inclusion probabilities. Thus the mean information is bounded by

```math
          \frac{f_m'(z)}{\ell+1}
          \le \frac{f_m(z)-f_m(z_*)}{(\ell+1)\delta z_*}
          =o(1).                                                     \tag{5}
```

The derivative is nonincreasing by data processing, and (4) gives the last step. For the interior assertion take $\delta$ so small that $`(1+\delta)\limsup qs<\ln2`$, and take $\beta\le\delta$.

To cover all sites when $qs\to0$, choose $B$ so large that $B s>z$ and $`1/B<\nu/2`$. Increase the inclusion probability to $B s$ on the first and last $2\ell$ sites. Every target in the omitted end intervals lies at one end of a length $\ell$ window entirely in the region of higher density. Its information is at most

```math
          \frac{f_\ell(Bs)}{\ell B s}\le (1+o(1))/B
```

in expectation, by the endpoint argument and (4). The increase only improves (5). Choose $\beta$ small enough that $4\beta B\ln2\le\delta$. For either version we have probabilities $`z_j`$ with

```math
       qz_j\le1,\qquad \sum_{j\in F}z_j\le (1+2\delta)b,
       \qquad \max_{i\text{ targeted}}\mathbb E J_i\le\nu .           \tag{6}
```

In the last expression the sample uses the probabilities $`z_j`$ and omits $i$.

## One set simultaneously for all targets

Select $M$ with independent probabilities $`qz_j`$, and independently give its members uniform colors from $1$ to $q$. For each target $i$ use the color sets $`A_a`$ with $i$ removed. Each has the required one-color law in (6). Write $`j_i(M)`$ for the conditional expectation of $`J_i(A_a)`$ given $M$. For $t>0$,

```math
 \mathbb E \exp(tq j_i(M))
   \le \mathbb E\exp\left(t\sum_{a=1}^q J_i(A_a)\right)
   \le \left(1+\frac{\nu}{\ln2}(e^{t\ln2}-1)\right)^q .              \tag{7}
```

The first inequality is conditional Jensen. For the second, the factors are nonnegative decreasing functions of their individual color sets. The [one-site averaging argument](a-common-set-of-positions-for-matching-every-power.md#signed-changes-after-arbitrary-deletions) bounds the expectation of their product by the product of their expectations, allowing an unselected outcome at each site. Use the chord of the exponential on $[0,\ln2]$ and (6).

For any fixed $\tau>0$, use $t=8/\tau$ and choose $\nu$ small enough that the parenthesis in (7) is at most $e^2$. Hence $`\Pr(j_i(M)>\tau)\le e^{-6q}\le s^6`$. The good events are increasing in $M$. By positive association they all hold with probability at least

```math
                       (1-s^6)^n\ge e^{-2ns^6}.
```

The chance of $`|M|>(1+3\delta)qb`$ is at most $`\exp(-c_\delta qb)`$ by the Bernoulli upper tail estimate and (6). Since $ns^6=o(qb)$ and $S\to\infty$, we can impose the size bound as well. Then $`\mathbb E d_i\le\sqrt{2\tau}`$ at each target by the lower information bound. Take $\delta,\tau$ tending to zero sufficiently slowly, making the choices of $\nu,B,\beta$ for each fixed pair first. This proves (2) and the interior assertion.

The same proof permits $q\ge T/L$ for some $L\to\infty$ sufficiently slowly along a given sequence in (1). For fixed $L$ use $t=8L/\tau$ and make the parenthesis in (7) at most $e^{2L}$. This gives the same failure bound $s^6$. Let $L=o(T)$ grow by diagonalization with the other tolerances.

## Many simultaneous translations with a common starting word

In the all-target case put $`\eta=\max_i j_i(M)=o(1)`$. Even after deleting any $Cq$ sites from $M$ for fixed $C>0$, the uniform matching guarantee persists. The original sample avoids those sites with probability at least $(1-1/q)^{Cq}$, bounded below, and conditional on avoidance has the required law.

For any fixed $D>0$ take an arbitrary list $I\subseteq F$ of at most $e^{Dq}$ positions. There is a number $\gamma=o(1)$ such that, with probability at least $1-\exp(-\omega(q))$ over a uniform binary word on $M$, the following holds simultaneously for every $E\subseteq F$ and every integer vector $c$ on $I$.
Writing $`Z_{M\setminus E}`$ for the sum of the surviving word,

```math
    Z_{M\setminus E}+\sum_{i\in I} c_i x^i\in Y_{M\setminus E}
     \qquad\left(|E|+\sum_{i\in I}|c_i|\le (1-\gamma)q\right).       \tag{8}
```

Indeed color the fixed $M$ uniformly as above. Each color fails to allow both unit changes at a given target with probability at most $2\eta/\ln2$, by the [disjoint-color proof](a-common-set-of-positions-for-matching-every-power.md#signed-changes-after-arbitrary-deletions). The probability that at least $\gamma q$ colors fail there is at most $2^q(2\eta/\ln2)^{\lceil\gamma q\rceil}$. Take $\gamma\to0$ slowly enough that $\gamma\ln(1/\eta)\to\infty$. A union bound covers the list. Discard colors meeting $E$ and assign a distinct good color to each unit change. Removing the auxiliary coloring leaves the claimed probability for the word alone.

For any one request we may take its support for the list. Thus the differences on $M\setminus E$ realize every such signed change on all of $F$. The stronger common starting word assertion uses a list chosen in advance.

## Prescribing half the sites while keeping the translations

Take $\lceil T\rceil\le q\le s^{-1/2}$, and keep (1). The common $M$ in (2) can be chosen along with $J\subseteq F\setminus M$ so that

```math
      \big||J|-n/2\big|=O(\sqrt{nS}),\qquad
      \ln|Y_J|=S-o(S).                                                \tag{9}
```

For **each** list $I$ as in (8) there is a set $`W_I\subseteq Y`$ of log size $S-o(S)$ with the following property. Every $`a\in W_I-W_I`$ and every change $`\sum_{i\in I}c_i x^i`$ with $`\sum|c_i|\le(1-\gamma)q`$ satisfy

```math
       a+\sum_{i\in I}c_i x^i
          \in \sum_{j\in J} u_j x^j
                   + Y_{F\setminus J}-Y_{F\setminus J}
               \qquad\text{for every }u\in\{-1,0,1\}^{J}.           \tag{10}
```

In particular take $`I=\{0\}`$. Each such $a$ lies in a consecutive block of radius $\lfloor(1-\gamma)q\rfloor$ of readings admitting **all** these prescriptions. At every $`2\le K\le |W_I|/(64n)`$ there are at least $`|W_I|/(32K)`$ distinct centers in $[n,p/K]$ by the [interval count (9)](fourier-mass-on-every-interval-at-one-multiplier.md#choosing-the-set-before-the-prime).

To prove (9), take a fair random $J$ on the complement of the random $M$ used in (7). Conditional on each $M$, a largest binary fiber there has mass at least $e^{-S}$. The chance that it realizes every binary pattern on $J$ is at least $e^{-S}$ by the [shattering estimate](fourier-mass-on-every-interval-at-one-multiplier.md#choosing-the-set-before-the-prime). The joint event of this and the desired size upper bound and information bounds on $M$ has probability at least $\tfrac12\exp(-S-2ns^6)$ for fixed tolerances. Marginally the sites of $J$ are independent with probabilities $`(1-qz_j)/2\ge1/4`$ eventually, since $qs\le\sqrt{s}$. Thus failure of the [log size bound (3)](half-the-binary-positions-free-at-full-log-size.md#the-two-large-sets) for $`Y_J`$ costs at most $e^{-4S}$ by monotonicity. Also $`\mathbb E|J|=n/2-O(qS)`$ and $qS\le\sqrt{nS}$. A deviation above $2\sqrt{nS}$ in absolute value costs at most $2 e^{-8S}$ by Hoeffding. We may therefore impose all conditions and then let the tolerances decrease slowly.

Fix $M,J$ and write $y$ for the value of the chosen fiber on $F\setminus M$. The entropy on $M$ is at least $S-o(S)$ by the lower bound argument, since it dominates the mean entropy on a sample of $M$. Restrict to good starting words in (8), an event of probability $1-o(1)$. The log size of their set of sums is still at least $S-o(S)$ by conditioning on the good event and its complement, since the latter has conditional entropy at most $S$ and the event indicator costs at most $\ln2$. Take $`W_I`$ to be $y$ plus these sums. One can apply the change to the first word in any difference using $M$ alone, and realize the two desired binary patterns in the fiber on $F\setminus M$ independently. This proves (10).

## A sufficient obstruction at fixed accuracy

For each large $n$ take a prime and multiplier minimizing $S$ among eligible pairs, breaking ties arbitrarily. Put $q=\max(1,\lceil\ln(n/S)\rceil)$. It would suffice to prove the following assertion at $n=2^j$ for a set of $j$ of positive upper density.

> Every $M$ of size at most $`1.01q\log_2|Y|`$ leaves at least one target with expected unmatched fraction at least $0.01$.

Indeed failure of uniform growth gives (1) on a density-one set of indices, and $qs\to0$ there, contradicting the assertion by (2). The same implication holds with any two fixed positive tolerances in place of the two one-percent margins. We have not proved this obstruction.
