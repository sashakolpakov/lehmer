# Entropy for site-dependent digits at every position

## A bound without sampling or deletions

Let $`\alpha`$ run through nontorsion algebraic units with $`H=\ln M(\alpha)\to0`$. Use any finite set $I$ of integer positions. Let $`V_i(T)`$ be independent random vector polynomials of fixed length $r$, degree at most $K$ and integer coefficients of magnitude at most $B$. Their laws $`\mu_i`$ are arbitrary and may change with the position and the unit. Put

~~~math
                Y=\sum_{i\in I}\alpha^i V_i(\alpha).
~~~

For $`1<\tau<\infty`$ write $`H_\tau(Y)=(1-\tau)^{-1}\ln\sum_y\Pr(Y=y)^\tau`$ and $`c=\tau/(\tau-1)`$. At infinity use negative log largest atom and $c=1$. In the rational coefficient space let $`U_i`$ range over affine subspaces, with linear direction $`\vec U_i`$. Define

~~~math
    \mathcal C=\min_{(U_i)}
       \left\{H\dim_{\mathbb Q}\sum_{i\in I}T^i\vec U_i
                      +c\sum_{i\in I}\mu_i(U_i^c)\right\}.             \tag{1}
~~~

The sum of spaces in (1) is taken formally in vector Laurent polynomials. Only finitely many choices matter, since we can use affine spans of intersections with the alphabet, replacing empty intersections by single points.

**Theorem.** Uniformly over all the positions and laws, with $r,K,B$ fixed and $`1\le c\le C`$ for any fixed $C$,

~~~math
                    \boxed{H_\tau(Y)\ge(1-o(1))\mathcal C.}           \tag{2}
~~~

There is no minimum size or density requirement. For scalar digits $`X_i`$ this gives

~~~math
     H_\tau\left(\sum_i\alpha^i X_i\right)
        \ge(1-o(1))\sum_i
               \min\big(H,c(1-\|\mu_i\|_\infty)\big).                 \tag{3}
~~~

Indeed the only choices are the line and its points. The same bound holds after multiplying each input by a different bounded integer polynomial in $`\alpha`$ of bounded degree with nonzero constant term. For a nonconstant input the support then lies on one line in polynomial space. Keeping that line contributes a direction independent of the others by its distinct lowest power.

## The full interval in the prime cycle

Suppose uniform exponential growth fails. Use any minimizing pair $(p,x)$ on the [retained dyadic bands](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands), with $p$ of bit length $n$, $x$ of order at least $n$, and

~~~math
             S=\ln\left|\sum_{i=0}^{n-1}\{0,x^i\}\right|,
                       \qquad s=S/n\to0.
~~~

Then (2)–(3) hold at $x$ on **every** subset of $[0,n)$ with $H$ replaced by $s$. For vector digits without polynomial overlap the cost is

~~~math
                  \sum_{i=0}^{n-1}
                      \min_{U}\{s\dim U+c\mu_i(U^c)\}.               \tag{4}
~~~

At omitted sites take constant inputs. If one common linear direction gives a minimizing affine subspace at every site, the entropy equals (4) up to $o(S)$. The same holds if one can do this separately on each of a bounded number of consecutive intervals. In particular this is exact to $o(S)$ for identical vector laws at every position.

For independent bits with probabilities $`\Pr(X_i=1)=s\lambda(i/n)`$, where $`\lambda`$ is a fixed bounded nonnegative Riemann integrable function, at every fixed order $`1<\tau\le\infty`$ we obtain

~~~math
     \boxed{\displaystyle
        \frac1S H_\tau\left(\sum_{i=0}^{n-1}x^i X_i\right)
                     \longrightarrow\int_0^1\min(1,c\lambda(u))\,du.} \tag{5}
~~~

Thus one interval can contain regions on different sides of the entropy threshold. For probabilities tending to zero much faster than $s$, (3) still gives a relative estimate. When every summand there takes its second value, the probability that all digits take their most likely values gives the matching upper bound $`c\sum_i-\ln\|\mu_i\|_\infty`$, also with relative error tending to zero. The scale $s$ itself is still allowed to tend to zero.

## Rare inputs on a long interval

First work at the unit with degree $d$ and width $N$ satisfying $`d\ln(6N)=o(M)`$, $`M=NH\to\infty`$. At each $`0\le i<N`$ allow any finite number of independent trials, each choosing zero or a nonzero member $v$ of a fixed finite list of integer vector polynomials. Its contribution in the latter case is $`\alpha^i v(\alpha)`$. Denote the probabilities of the nonzero choices in trial $a$ at $i$ by $`p_{iav}`$ and put

~~~math
    p_{ia}=\sum_v p_{iav},\qquad p_{iv}^*=\sum_a p_{iav},
           \qquad \sum_a p_{ia}\le C_1 H,\qquad P=\sum_{i,a}p_{ia}.
~~~

Here $`C_1`$ is fixed. Denote the sum of the contributions by $Y$. Write $R(J)$ for the rank over $`\mathbb Q`$ of the formal polynomials $T^i v$ for pairs $`(i,v)\in J`$. We claim that

~~~math
      H_\tau(Y)\ \ge\ \mathcal L-o(M),\qquad
      \mathcal L=\min_J\left\{ H R(J)+c\sum_{(i,v)\notin J}p_{iv}^*\right\}.
                                                                        \tag{6}
~~~

The error is uniform even in the number of trials. Later this permits repeated independent copies at the same position.

Let $`\mu`$ be the law of the array of counts of the pairs $(i,v)$, with trial identities forgotten. Use the [variational formula (4)](shannon-entropy-on-critical-samples.md#variational-identities) for the sum map $`\Phi`$. It suffices to bound

~~~math
               \mathsf H(\Phi\pi)+cD(\pi\Vert\mu)
~~~

from below for every law $`\pi\ll\mu`$. Here $`\mathsf H`$ is Shannon entropy and $D$ is relative entropy. For $c=1$ the same minimum formula holds because on the output it minimizes expected negative log mass, attained at a largest atom. We can assume $`D(\pi\Vert\mu)=O(M)`$ since $`\mathcal L\le cP=O(M)`$.

Let $k$ be the total count. Its exponential moment under $`\mu`$ is at most $`\exp((\mathrm e-1)P)`$, so under $`\pi`$ its mean is $O(M)$ by the entropy inequality. Its entropy under $`\pi`$ is $`O(\ln(2+M))`$ by comparison with a geometric law of that mean. On conditioning $`\pi`$ on $k$, the average output entropy can only decrease and the average divergence from the **unconditioned** $`\mu`$ increases by exactly $`\mathsf H_\pi(k)`$. Thus we may prove the lower bound for laws $`\pi`$ of fixed total $k$, uniformly in that total. If their objective exceeds $cP$ there is nothing to prove. Otherwise $`D(\pi\Vert\mu)=O(M)`$ and $k=O(M)$ by the same exponential moment.

### Ordering the occurrences

Put $`\omega_{iv}=\sum_a p_{iav}/(1-p_{ia})`$. For any count array $u$,

~~~math
            \mu(u)\le e^{-P}\prod_{i,v}
                       \frac{\omega_{iv}^{u_{iv}}}{u_{iv}!}.          \tag{7}
~~~

Indeed the probability generating polynomial has constant prefactor $`\prod_{i,a}(1-p_{ia})\le e^{-P}`$. Bound each remaining factor $`1+\sum_v p_{iav}z_{iv}/(1-p_{ia})`$ coefficientwise by the exponential of its linear part. In particular $`\omega_{iv}=p_{iv}^*(1+O(H))`$. If $k=o(M)$ then

~~~math
          D(\pi\Vert\mu)\ge-\ln\mu\{\text{total}=k\}
                     \ge P+\ln k!-k\ln(C_3 M)\ge P-o(M),
~~~

summing (7), for a fixed sufficiently large $`C_3`$ and with the last term zero at $k=0$. So along any possible violating subsequence we can pass to $`k\asymp M`$.

Order the occurrences uniformly given the counts to form a length $k$ list $`\mathcal Y`$ of letters $(i,v)$. It is exchangeable. Since there are $`k!/\prod u_{iv}!`$ orders, the factorials cancel in (7) and

~~~math
        D(\pi\Vert\mu)\ge P+\ln k!-\mathsf H(\mathcal Y)
                            -k\mathbb E\ln\omega_{\mathcal Y_1}.     \tag{8}
~~~

In particular $`\mathsf H(\mathcal Y)\ge k\ln N-O(M)`$ since $`\max\omega_{iv}=O(H)`$, $`k\asymp NH`$ and the divergence is $O(M)$. Only letters with positive $`\omega`$ can occur.

### One word with a variable output

Use a prefix $A$ of length $b$, a block of length $l$ and the remaining suffix. Write $`\nu`$ for the conditional next-letter law given $A$. Mark the set $J$ of pairs of mass at least $`\eta/N`$, for a fixed small $`\eta>0`$. Let $Z$ be the block sum. For any $`\xi>0`$ we can arrange, on a further subsequence,

~~~math
 \begin{aligned}
       \mathsf H(\mathcal Y)&\le k\mathbb E\mathsf H(\nu)+O(b),
       \\ \mathsf H(\mathcal Y)&\le k\mathbb E\mathsf H(\nu)+O(b)
                            -\mathsf H(Z\mid A)+\mathsf H(\Phi\pi),
       \\ \mathsf H(Z\mid A)&\ge H\mathbb E R(J)-\xi M .
 \end{aligned} \tag{9}
~~~

Here is the change from the [exchangeable block comparison (6)–(7)](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#many-words-in-one-fiber). The one-letter conditional entropies decrease, and by (8) stay between $`\ln N-O(1)`$ and $`\ln N+O(1)`$ through the first half. Thus exposing the prefix and bounding the remaining letters separately costs at most the first line. The conditional mutual information between block and suffix is at least $`\mathsf H(Z\mid A)-\mathsf H(\Phi\pi)`$ since given prefix and suffix, the block sum differs from the output by a known translation. This proves the second line and gives $`\mathsf H(Z\mid A)=O(M)`$ using (8) and the objective bound.

For the third line first fix the probe constant $L$ in the [local polynomial rank theorem (1)](../2026-12-20/the-entropy-of-arbitrary-local-polynomial-directions.md#the-rank-bound) at error $`\xi/2`$ in units of $M$, using its vector version. At fixed $`\eta,L`$ choose a small drop $`\kappa>0`$. The bounded variation through half the word gives a block with next-letter entropy drop at most $`\kappa`$, $`b\le\kappa l`$, $`b+l\le k/2`$ and $`\theta=l/M`$ bounded below at fixed $`\kappa`$. Use more consecutive intervals than the variation bound divided by $`\kappa`$, with endpoints growing by a fixed factor larger than $`1+1/\kappa`$, scaled to end by $k/2$.

Given the prefix, offer Poisson counts of mean $`\delta H/p_0`$ on each marked pair and accept copies with probability $`p_0=\exp(-L/\delta)`$. By the [independent probe comparison (4)–(9)](../2026-12-20/transferring-independent-probes-to-two-coloured-signings.md#leaving-a-slot-available) their sum entropy given prefix and counts is at most

~~~math
              \mathsf H(Z\mid A)+M\left[
                \kappa\theta+O\left(\eta^{-1}
                    (\delta/\theta+L\sqrt\kappa)\right)+o(1)\right].
~~~

That comparison uses exchangeability, the drop bound, the marked mass cutoff and the $O(M)$ bound on conditional block sum entropy. It allows repeated letters. Taking $`\kappa`$ small and then $`\delta`$ small relative to the resulting lower bound on $`\theta`$ proves the last line of (9) by the rank theorem. In particular $b/M$ may be made arbitrarily small.

### Balancing the two costs

Set $`t_{iv}=k\nu(i,v)`$ and define

~~~math
    L(\nu)=\sum_{i,v}\left(
       p_{iv}^*+t_{iv}\ln(t_{iv}/\omega_{iv})-t_{iv}\right),
~~~

taking a zero logarithmic term at $`t_{iv}=0`$. Exchangeability makes $`\mathbb E\sum\nu(i,v)\ln\omega_{iv}=\mathbb E\ln\omega_{\mathcal Y_1}`$ exactly, even for very small nonzero probabilities. Thus (8), $`\ln k!\ge k\ln k-k`$ and the two entropy upper bounds in (9) give respectively

~~~math
 \begin{aligned}
         D(\pi\Vert\mu)&\ge \mathbb E L(\nu)-O(b),
         \\ D(\pi\Vert\mu)+\mathsf H(\Phi\pi)
               &\ge \mathbb E[L(\nu)+H R(J)]-\xi M-O(b).
 \end{aligned}
~~~

Each summand of $`L(\nu)`$ is at least $`p_{iv}^*-\omega_{iv}`$ by minimization in $`t_{iv}`$, costing $O(HM)$ in total. On unmarked pairs $`t_{iv}\le k\eta/N=O(\eta H)`$ and $`\omega_{iv}=O(H)`$, so the summand is at least $`p_{iv}^*-O(H\eta\ln(1/\eta))`$. Adding $c-1$ times the first inequality to the second gives (6) by the defining minimum, taking $`\eta,\xi`$ and then $b/M$ sufficiently small. All estimates in this argument are uniform for bounded $c$.

## Relative errors on arbitrary sets of positions

We now prove the relative version $`H_\tau(Y)\ge(1-o(1))\mathcal L`$ of (6) without the width and degree hypotheses. Start with any finite rare experiment as in (6), on any integer sites, retaining only the bound $`C_1 H`$ on total nonzero probability at each position. The polynomial degrees are at most $K$. Give the individual directions weights $`c p_{iv}^*/H`$, of total $W$ over the experiment. Write $`G=\mathcal L/H`$. Then

~~~math
                G\le W\le (1+(K+1)CC_1)G.                            \tag{10}
~~~

For any chosen list in (6), sites with at least one chosen direction number at most $(K+1)$ times the rank. Indeed one residue modulo $K+1$ contains at least that fraction of the sites, and on it the polynomial supports are disjoint. The chosen weight is thus at most $`(K+1)CC_1`$ times the rank. The remaining weight is paid in full.

For fixed $`L>K`$, cut the integer line into blocks of length $L$. Choose an offset so that the last $K$ sites of the blocks contain at most $KW/L$ weight, and drop those trials. Independent convolution cannot decrease entropy, so a lower bound for the trimmed experiment suffices. Dropping trials costs at most the removed weight in $G$, since a minimizing list on the remaining trials can pay for the rest as omissions. The remaining contributions lie in disjoint coefficient ranges across blocks, so their minimum cost is the sum of block costs.

Within a block translate directions back to its first exponent. Write $w$ for the array of weights of the resulting polynomial directions of degrees below $L$, adding weights of identical directions. Its total $a$ is at most $`A_0=LCC_1`$. The normalized cost of the block is

~~~math
           g(w)=\min_U\left\{\dim U+\sum_{v\notin U}w_v\right\},
~~~

where $U$ is linear. This is the rank minimum since all directions in the span of a chosen list may be kept for free. Let $W'$ and $G'$ be the sums of $a$ and $g(w)$ over the remaining blocks.

### Repeating the blocks

Suppose the trimmed word spans $D$ consecutive blocks, allowing empty ones. If $W'=0$ the trimming bound already suffices. Otherwise take $N$ very large along the sequence so that $D=o(N)$ and $`d\ln(6NL)=o(NLH)`$. For each of the $N-D+1$ possible block translates into $[0,NL)$ put an independent Poisson number of copies of mean $`\theta/W'`$, for a fixed small $`\theta>0`$. Every copy uses independent digits. In this argument the random placement only selects a deterministic system to which we apply (6).

At a target block let the incoming arrays be $`w_j`$ with totals $`a_j`$, and put

~~~math
                    a=\sum_j a_j,\qquad P_2=\sum_{j\ne l}a_j a_l .
~~~

The expected $a$ is at most $`\theta`$, and $`\mathbb E P_2\le\theta^2`$ by the second factorial moment of a Poisson count, including different copies at the same translate. If $`a>2A_0+1`$ drop this entire target block, and otherwise keep it with combined weight array $`\sum_j w_j`$. In either case its remaining cost is at least

~~~math
                       \sum_j g(w_j)-2P_2 .                          \tag{11}
~~~

Indeed for $`a\le1`$ the combined cost equals $a$. If the block is dropped, $`P_2\ge a(a-A_0)\ge a`$. Otherwise for $`a>1`$ the combined cost dominates each individual cost by monotonicity, so the loss is at most $`a-\max_j a_j`$ by keeping the heaviest array. Now $`P_2\ge a(a-\max_j a_j)`$.

For every placement the retained experiment fits (6) at width $NL$. Regard each individual translated trial as starting at its block's first site, with its local shift included in the vector polynomial. The finite alphabet is fixed at this $L$, and the per-site nonzero sum is at most $`(2A_0+1)H`$. The formal rank splits over target blocks. Thus (6) and (11) bound the entropy from below. From above it is at most the number of copies times the entropy $E'$ of a single trimmed word, since dropping independent trials cannot increase entropy and adding independent outputs costs at most their joint entropy. Taking expectations gives

~~~math
       (N-D+1)\frac{\theta}{W'} E'
       \ge H\left((N-D+1)\frac{\theta}{W'}G'-2N\theta^2\right)
                                                     -o_L(NH).
~~~

The error is uniform in the placement and $L$ is fixed. Consequently the original entropy is at least

~~~math
               H\big(G-KW/L-O(\theta W)-o_{L,\theta}(W)\big).
~~~

Use (10), choosing $L$ large and $`\theta`$ small before the sequence limit. This proves the relative claim, even when the original total weight tends to zero. The long width is auxiliary and can be chosen independently of any reduction prime.

## General input laws

At each site set $`q_i(v)=\min(\mu_i(v),H)`$ and $`u_i=\sum_v q_i(v)`$. Eventually $`u_i<1`$ because the alphabet is fixed. Independently choose a base $`b_i`$ from the normalized residual law $`(\mu_i-q_i)/(1-u_i)`$. Given this base, output $`b_i`$ with probability $`1-u_i`$ and replace it by $v$ with probability $`q_i(v)`$. The marginal is $`\mu_i`$.

Conditional on all bases and after subtracting their fixed contribution, the inputs are rare, with nonzero directions $`v-b_i`$ of probabilities $`q_i(v)`$ for $`v\ne b_i`$. Their cost $`\mathcal L`$ is at least (1). Indeed from any chosen list at a site take the affine space through $`b_i`$ in the chosen directions. Enlarge it to include every omitted symbol of original mass greater than $H$. Each such enlargement costs at most one more dimension after all shifts, paid by the omitted charge $`cH\ge H`$. Every symbol still outside is charged at its original mass times $c$. This produces a candidate in (1) costing no more than the list. Apply the relative estimate conditionally. The entropy of a mixture is at least the smallest constituent entropy by convexity of the power sum, or directly by maxima at infinity. This proves (2).

## Reduction and upper bounds

By the [retained band estimates](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands) one can use a unit $`\alpha`$ reducing to $x$ with $`H\sim s`$ and $`d\ln(6n)=o(S)`$. Every difference in any coordinate has bounded coefficients and width at most $n+K$. Its absolute norm if nonzero at the unit is at most

~~~math
                     (C_2 n)^d\exp((n+K)H)=\exp(o(n))\lt p
~~~

for a fixed $`C_2`$, so no such difference can vanish at the prime. Hence the entire output partition agrees. Replacing $H$ by $s$ in the nonnegative cost changes it by a factor $1+o(1)$.

For ordinary vector digits suppose the minimizing directions in (4) agree on a consecutive interval of length $l$, with common dimension $j$. The individual translates may vary. The missed masses $`a_i`$ there are at most $rs/c$ by testing the full space. With probability $`\prod_i(1-a_i)`$ all inputs on this interval lie in the designated translates. On this event choose $j$ fixed coefficient coordinates injective on the common direction. Knowing their sums at the unit determines the other coordinates by affine reconstruction with the specified translations. Each scalar sum has at most $`\exp(lH+O_B(d\ln(6n)))`$ possibilities by the [embedding box estimate](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget), shifting the interval to start at zero. Reduction can only reduce this number.

An event of probability $`P_0`$ on which there are at most $R$ possible outputs gives $`H_\tau(Y)\le\ln R-c\ln P_0`$ by the power mean inequality, also at infinity. Thus the interval contributes at most

~~~math
               jl s+c\sum_i a_i+o(S)
~~~

since $`\sum a_i^2=O(ns^2)=o(S)`$. Add over the bounded number of intervals by independence. This proves the matching estimate.

Finally for (5) take a fixed partition of $[0,1]$. In each interval the ordinary support bound gives an upper bound equal to its length times $S$ plus $o(S)$. The event of all zeros there gives an upper bound of $`cs\sum_i\lambda(i/n)+o(S)`$. Sum the smaller bounds over the partition, divide by $S$ and take the sequence limit. Refining the partition gives the integral in (5) by Riemann integrability. Equation (3) gives the reverse inequality directly.
