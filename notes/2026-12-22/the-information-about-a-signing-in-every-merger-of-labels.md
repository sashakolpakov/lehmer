# The information about a signing in every merger of labels

In the [critical partition experiment](the-probability-of-bisecting-every-class-of-an-equal-partition.md#a-finite-test-with-exactly-one-completion), each original colour determines a class of $k=n/q$ positions. A signing works if the signed count and the signed sum of powers vanish separately on every class. The following law describes how much of that signing can be recovered after replacing the colours by arbitrary groups of colours.

## The information law

Use the long factorial widths and prime reductions in the cited experiment, with $H\to0$ the log measure of the current algebraic unit and $qH\to\ln2$. In particular $k$ is even, $q\ln(n+1)=o(n)$ and $M=nH\sim k\ln2$. Write $C$ for the sequence of fine labels and $S$ for any successful signing of that sequence. Use **any** joint law on such pairs with

~~~math
                        \mathsf H(C)\ge n\ln q-o(n).                 \tag{1}
~~~

Here $\mathsf H$ denotes entropy in nats. For instance take uniform equal partitions conditional on any family of successful partitions of probability $e^{-o(n)}$, then select one signing by any rule. Such families exist at this threshold if uniform exponential growth fails.

Let $\pi$ be any partition of the $q$ labels into $r$ nonempty groups. Write $`C_\pi`$ for the coarsened sequence, and $`T(C_\pi)`$ for the number of signings that work after coarsening. Then uniformly in $\pi$,

~~~math
 \boxed{\begin{aligned}
       \mathsf H(S\mid C_\pi)
          &=\mathbb E\ln T(C_\pi)+o(n)
          \\ &=(1-r/q)n\ln2+o(n),
       \\ \mathsf I(S;C_\pi)&=(r/q)n\ln2+o(n).
 \end{aligned}}                                                       \tag{2}
~~~

Thus even after seeing *which* positions lie in each group, the remaining entropy depends to first order just on how many groups there are. In particular $S$ alone has entropy $n\ln2-o(n)$ and the original $C$ determines it up to $o(n)$ bits.

The statement also gives an exponential bound. For each fixed $\epsilon>0$, consider a list rule that for each $\pi$ takes $`C_\pi`$ and proposes at most

~~~math
                2^{(1-r/q-\epsilon)n}
~~~

signings. On an unrestricted uniform equal partition the probability that **any** merger's list contains **any** successful fine signing is at most $`e^{-c_\epsilon n}`$ for all sufficiently large inputs in this regime. Otherwise on a subsequence one can select a successful prediction on a family of probability $e^{-o(n)}$. There are at most $q^q=e^{o(n)}$ mergers, so some fixed merger retains this probability. The conditional entropy on its list contradicts (2).

## A biased atom estimate on one random set

For a uniform $m$-subset $A$ of the $n$ positions, $m/M\to\lambda\in(0,\infty)$, take independent bits of probability $`p_0\in(0,1/2]`$. Write $D(A)$ for the largest probability of a single value of

~~~math
                         \sum_{i\in A}\epsilon_i B_i\alpha^i,
~~~

maximized also over arbitrary signs $`\epsilon_i`$. This estimate ignores the count coordinate and is unchanged under the reductions used here. Indeed differences at fixed signs are ternary. For any fixed $s>0$,

~~~math
    \ln\mathbb E_m D(A)^s
       \le \max_{0\le z\le1}
             \{m\ln(z+(1-z)(1-p_0)^s)-sMz\}+o(M).                  \tag{3}
~~~

We give the weighted modification of the [largest fiber proof](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#many-words-in-one-fiber). The key feature is payment of the largest bit probability for each coordinate determined by others.

Put $`U=\sum_{|A|=m}D(A)^s`$, fix an integer $l>\max(s,1)$, and put $\tau=s/l$. Choose $A$ proportionally to $D(A)^s$ and use a maximizing sign list and target for each set. Conditional on $A$, sample $l$ words independently from the product bit law conditioned to hit that target. Order the positions uniformly. Let $`Y_0`$ be the ordered positions and $Y$ the ordered letters consisting of position $i$ and the vector $b$ of $l$ digits **after** multiplying by $`\epsilon_i`$. Let $\nu(b)$ denote the product probability of the absolute bits before conditioning. The entropy identity becomes

~~~math
 \ln(m!U)=(1-\tau)\mathsf H(Y_0)
            +\tau\mathsf H(Y)+\tau\mathbb E\sum_{(i,b)\in Y}\ln\nu(b).
                                                                    \tag{4}
~~~

Indeed $`\mathsf H(Y\mid Y_0)`$ plus the expected log product weight is $`l\,\mathbb E\ln D(A)`$. Also $`D(A)\ge(1-p_0)^m`$ by the zero word, so $`\mathsf H(Y_0)\ge m\ln n-O_{s,p_0}(m)`$.

For clarity, use exactly the [exchangeable prefix and following block estimates (6) and (7)](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#many-words-in-one-fiber) for the letters with directions $`(b_2-b_1,\ldots,b_l-b_1)`$. Their sum weighted by the powers vanishes, the letters are from a fixed finite digit alphabet at each position, and the required position entropy bound was just checked. These estimates use exchangeability, the zero total and the entropy bound, so they still apply for the biased sampling. If $\pi$ is the next-letter law given that prefix, $\rho$ its position marginal and $`d_i`$ the rank of the directions of the letters with $\pi(i,b)\ge\delta/n$ at site $i$, they give the upper bound on (4)

~~~math
 m\,\mathbb E\left[(1-\tau)\mathsf H(\rho)+\tau\mathsf H(\pi)
                       +\tau\sum_{i,b}\pi(i,b)\ln\nu(b)\right]
       -\tau H\,\mathbb E\sum_i d_i+\epsilon M+o(M).
~~~

Here $\epsilon$ can be arbitrarily small with $\delta$ sufficiently small and the prefix parameters then chosen accordingly. The weight term is exact by exchangeability.

For each fixed orientation the marked vectors $b$ lie in a linear space of dimension at most $`d_i+1`$ by taking the inverse image of their difference span. Some $`d_i+1`$ coordinates therefore determine all the others. Summing product weights on the marked letters for both possible orientations gives

~~~math
                 \sum_{b\ {\rm marked\ at}\ i}\nu(b)
                          \le 2(1-p_0)^{l-d_i-1}.
~~~

Conditional digit entropy plus expected log weight is bounded by the log of the displayed quantity on the marked part by nonnegative relative entropy. Splitting off the unmarked letters costs $`O_{l,p_0}(\delta\ln(1/\delta))`$ in the one-letter average since their total mass is $`O_l(\delta)`$ and all log weights and the displayed log bounds are bounded at fixed $`l,p_0`$. Optimizing over the position law by the same entropy inequality gives an upper bound for the bracket of

~~~math
               \ln\sum_i\left(2(1-p_0)^{l-d_i-1}\right)^\tau
                      +O_{l,p_0}(\delta\ln(1/\delta)).
~~~

Bound the exponential in $`d_i/l`$ by its chord on $[0,1]$ and use $`z=(nl)^{-1}\sum_i d_i`$. After subtracting $\ln(m!\binom nm)=m\ln n+o(M)$ the excess over the right side of (3) is at most $`m\tau\ln(2/(1-p_0))+\epsilon M+O_{l,p_0}(m\delta\ln(1/\delta))+o(M)`$. Send the error tolerances to zero at fixed $l$, then let $l$ increase. This proves (3).

In particular the right derivative at $s=0$ of the maximum divided by $M$, in the limit $m/M\to\lambda$, is

~~~math
                      -\min(1,\lambda\ln(1/(1-p_0))).
~~~

This follows by uniform Taylor expansion in $z$. When $m=ak$ for any **fixed** integer $a\ge2$ and $`p_0=1/a`$ the answer is $-1$, since $a\ln(a/(a-1))\ge1>\ln2$. Thus for any fixed $\epsilon>0$ and large widths,

~~~math
             \Pr_m(D(A)>e^{-(1-\epsilon)M})\le e^{-c_{a,\epsilon} M}
                                                                    \tag{5}
~~~

by taking a sufficiently small fixed $s>0$ and applying Markov.

## Revealing one fine class at a time

Write $`a_j`$ for the size in labels of group $j$ in $\pi$. Under (1), data processing from independent uniform fine labels gives

~~~math
 \begin{aligned}
     \mathsf H(C_\pi)&=n\ln q-k\sum_j a_j\ln a_j+o(n),
     \\ \mathsf H(C\mid C_\pi)&=k\sum_j a_j\ln a_j+o(n).
 \end{aligned}                                                       \tag{6}
~~~

The coarse product reference probabilities are $`a_j/q`$, and the counts $`a_j k`$ are fixed. Each probability is at least $1/q>H$ eventually. By the [unequal probability upper bound (5)](the-probability-of-bisecting-every-class-of-an-equal-partition.md#two-estimates-for-unequal-colour-probabilities), the reference expectation of $`T(C_\pi)`$ is at most $2^n\exp(-rM+o(n))$. Relative entropy from that reference is $o(n)$, so

~~~math
             \mathsf H(S\mid C_\pi)
             \le\mathbb E\ln T(C_\pi)\le n\ln2-rM+o(n).             \tag{7}
~~~

Indeed the last bound follows by tilting the reference law by $T$. The upper bound proof uses only the count of groups $r\le q$ and the minimum probability, hence is uniform.

First assume $`a_j\le L`$ for some fixed $L$. Given $`S,C_\pi`$, reveal the fine classes in each group in a fixed order until one remains. When $a$ classes remain let $A$ be the $ak$ sites still available there. The next $k$-set must read zero with its given signs. The number of possibilities is at most

~~~math
                 \binom{ak}{k}(ak+1)D(A),                            \tag{8}
~~~

using $`p_0=1/a`$. Indeed that Bernoulli law conditional on size $k$ gives a uniform $k$-set, and size $k$ is a mode.

The masks $A$ at a fixed step size $a$ are unions of disjoint groups of fine labels. The sum of their marginal relative entropies from independent Bernoulli masks of density $a/q$ is $o(n)$. To see this, map each site's label to its group at that step, with an extra label for all unused sites. The total relative entropy from the corresponding product reference is $o(n)$ by (1). The [one-site divergence comparison and its chain rule proof](the-probability-of-bisecting-every-class-of-an-equal-partition.md#the-cost-of-requiring-disjointness) apply also for unequal probabilities here. For an individual site probability $u$ the binary divergence is bounded by

~~~math
         \frac{\ln(1/u)}{\ln(1/u)-1+u}
                    \left(t\ln(t/u)-t+u\right)
~~~

at actual probability $t$. Only the groups of probability $a/q$ are needed in the sum and the extra label's term in the full divergence is nonnegative. The factor for the groups is at most two for large $q$. This proves the claim. Each mask has fixed size, so replacing its reference by a uniform $ak$-set can only decrease the divergence.

By (5) and data processing to the exceptional event, each marginal divergence is at least the actual exceptional probability times $`c_{a,\epsilon}M`$ minus $\ln2$. Since $q=o(n)$, all exceptional probabilities summed over the steps with $2\le a\le L$ are $o(n/M)$. Off that event the log gain from $D(A)$ in (8) is at least $(1-\epsilon)M$ and on it we still have $D(A)\le1$. Summing conditional log counts and sending $\epsilon$ to zero gives

~~~math
     \mathsf H(C\mid S,C_\pi)
          \le k\sum_j a_j\ln a_j-(q-r)M+o(n).                       \tag{9}
~~~

Here the binomial factors multiply to the multinomial refinement counts, at most $`\prod_j a_j^{k a_j}`$. All factors $ak+1$ together cost $o(n)$. The signs may depend on the entire partition because (5) is uniform over all orientations.

By (6) and (9), $`\mathsf H(S\mid C_\pi)\ge\mathsf I(S;C\mid C_\pi)\ge(q-r)M-o(n)`$. This matches (7). For general groups refine each into groups of at most $L$ labels, creating at most $q/L$ additional groups. Conditioning on the refinement can only decrease the entropy of $S$, so the lower bound loses at most $`qM/L+o_L(n)`$. Let $L$ increase after taking limits. This proves the first two lines of (2). The one-group case gives the entropy of $S$ itself, completing (2).

## The joint entropy after arbitrary sign flips by colour

There is a consequence involving no merger in the observation. For any fixed maps $`f_1,\ldots,f_b:[q]\to\{\pm1\}`$, write $`S_i^{(j)}=S_i f_j(C_i)`$. All these signings return on every fine class. Give two colours the same name when their $b$-tuples of function values agree up to a common sign. Suppose there are $r$ names of frequencies $`p_1,\ldots,p_r`$ among the $q$ colours. Then

~~~math
   \mathsf H(S^{(1)},\ldots,S^{(b)})
         =n\left(-\sum_j p_j\ln p_j+(1-r/q)\ln2\right)+o(n).        \tag{10}
~~~

Indeed the products with the first signing recover exactly the name sequence. That sequence together with the first signing conversely recovers all $b$ signings. Apply (6) and (2) to the first signing. The error depends only on the merger estimates, even if the number of maps grows.

For example, label the colours by all binary strings of length $a$, so $q=2^a$ in this example. For each binary vector $v$ multiply the original signs by $`(-1)^{v\cdot C_i}`$. For any nonempty family of vectors of affine rank $d$ there are $2^d$ equally frequent names. Thus the joint entropy in bits per position is

~~~math
                            d+1-2^d/q+o(1).
~~~

The power-of-two example only requires the stated critical regime when that choice of $q$ is available. Equation (10) itself has no arithmetic restriction on $q$.
