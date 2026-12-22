# The sharp inverse moment threshold over all prime cycles

This gives a uniform upper bound through an explicit positive exponent. Any extension of the zero exponential rate beyond that exponent would prove uniform growth. The statistic uses two ordinary counts, one of them averaged over subsets of a sampled list.

## The prime cycle inequality

Let $p$ be an $n$-bit prime and $x$ of order at least $n$. Fix any even $k=k(n)\to\infty$ with $k=o(\sqrt n)$, for example $`k=2\lfloor\log_2 n\rfloor`$. For a fixed integer $D\ge2$ set $W=Dk$, $m=k/2$. Use the powers of $x$ beginning with exponent zero. Write $`Y_A`$ for the number of distinct binary sums on $A$. Take a uniform $k$-subset $T$ of $[0,W)$ and set

~~~math
       B_W=\min\left(2^m,Y_{[0,W^2)}^{1/W}\right),\qquad
       Z(T)=\binom km^{-1}\sum_{A\subseteq T,\ |A|=m}Y_A .
~~~

For $q>0$ put

~~~math
        F_D(n,q)=\max_{p,x}\frac1k\ln
                          \mathbb E_T\left(\frac{B_W}{Z(T)}\right)^q .
~~~

This is nonnegative since $x=2$ is eligible and all the binary words through width $W^2$ have distinct sums for large enough $n$ at fixed $D$.

Write $h=(\ln2)/2$ and let $`q_*`$ be the unique positive solution of $(2/3)^q=1-qh$. The following holds unconditionally.

~~~math
       \boxed{\displaystyle
          \limsup_{D\to\infty}\limsup_{n\to\infty}
              F_D(n,q)=0\qquad(0\lt q\le q_*).}                        \tag{1}
~~~

Let $\Lambda(q)$ be the maximum in [the exact moment formula (2)](the-exact-loss-in-the-mean-count-on-half-of-a-random-sample.md#the-law). For every fixed $q>0$,

~~~math
 \boxed{\displaystyle
  \begin{aligned}
        \liminf_{D\to\infty}\liminf_{n\to\infty}F_D(n,q)
         &=\limsup_{D\to\infty}\limsup_{n\to\infty}F_D(n,q)
         \\ &=\begin{cases}
               0&\text{under uniform exponential growth},
               \\ \Lambda(q)&\text{if uniform exponential growth fails}.
            \end{cases}
  \end{aligned}}                                                     \tag{2}
~~~

Uniform exponential growth refers to a lower bound $e^{cn}$ on $`Y_{[0,n)}`$ for some absolute $c>0$ at every sufficiently large eligible input. Since $\Lambda(q)>0$ for every $`q>q_*`$, **one fixed exponent above the threshold** with a strict upper bound below $\Lambda(q)$ for the lower limits suffices. At $q=1$ this just concerns the harmonic mean of $Z(T)$. For instance a bound below

~~~math
               \ln(29/30)+(\ln2)/20>0
~~~

suffices, by taking mass $1/10$ at $-h$ and the rest at zero in the [two-point lower bound](the-exact-loss-in-the-mean-count-on-half-of-a-random-sample.md#the-threshold). The strict improvement above $`q_*`$ remains open.

## From a long list to shorter blocks

We first prove the upper bound $\Lambda(q)$ for the following setting. Work at a nontorsion algebraic unit $\beta$ of degree $d\le W$ and log measure $H\to0$, with $D,k\to\infty$ and $DH$ bounded away from zero and infinity. The symbols for counts now refer to $\beta$. We prove

~~~math
       \limsup \frac1k\ln\mathbb E_T
                 \left(\frac{\exp(\min(mL,WH))}{Z(T)}\right)^q
                          \le\Lambda(q),\qquad L=\ln2.               \tag{3}
~~~

The condition $d\ln W=o(k)$ might fail. Use $b=W$ disjoint consecutive blocks of length $W$, total length $N=bW$. We have $NH\asymp bk$ and need $d\ln(6N)=o(bk)$. Here and in this proof we take $\ln W=o(k)$, which suffices for (2) by a diagonal choice explained below. Let $A$ be a uniform set with exactly $m$ sites per block. On each block the powers differ from the original list by a common nonzero scalar.

Apply the [simultaneous list argument (3)](the-exact-loss-in-the-mean-count-on-half-of-a-random-sample.md#a-list-that-works-simultaneously-on-the-inner-samples) on the long interval. Outside an event of probability $\exp(-\omega(bk))$,

~~~math
     \ln Y_A\ge bmL+
          \min_F\left\{H\sum_{i\lt N}F_i-L\sum_{i\in A}F_i\right\}
                         -o(bk) .                                    \tag{4}
~~~

Here $\omega(bk)/(bk)\to\infty$ in the exceptional exponent, and the deterministic list has size $\exp(o(bk))$. For clarity, the proof there requires only that every subcollection of probability at least $e^{-Cbk}$ have relative entropy $`O_C(bk)`$ against independent retention with odds $H$. Indeed the log probability of the prescribed sizes under that law is
$b(\ln\binom Wm+m\ln H-W\ln(1+H))=O(bk)$ since $WH\asymp k$. Use the deletion estimate and the short description bound exactly as there, retaining the coefficient $H$ before the population sum. The cost range is $O(bk)$, so the same successive removal works.

Write $`T_j`$ for independent $k$-samples, one in each block, and $`A_j`$ for any half of $`T_j`$. Except on a set of probability $\exp(-\omega(bk))$, (4) holds simultaneously for all their unions by the union bound over at most $2^{bk}$ choices. We have $`Y_A\le\prod_j Y_{A_j}`$. Also

~~~math
     bmL+H\sum_{i\lt N}F_i
        \ge b\min(mL,WH)+\frac{mL}{W}\sum_{i\lt N} F_i
~~~

because $`0\le F_i\le1`$. Thus the same inequality holds for the log of the product, with the latter lower bound substituted in (4).

Use the [inner average argument (4)](the-exact-loss-in-the-mean-count-on-half-of-a-random-sample.md#taking-the-average-inside-the-logarithm) with one constraint $`\sum_{i\in T_j}p_i=m`$ per block. With $g(t)=\ln(1+\tanh t)$ it gives

~~~math
      \frac1k\sum_{j=1}^b\ln\frac{\exp(\min(mL,WH))}{Z(T_j)}
          \le o(b)+\max_t\sum_{j=1}^b
                \left(\langle g(t)\rangle_{T_j}-\bar t_j\right).      \tag{5}
~~~

Here $`\bar t_j`$ is the mean over block $j$, and $`\langle\cdot\rangle_{T_j}`$ is the mean over its $k$ sites in the sample. The list has size $\exp(o(bk))$. In detail, the independent rounding needs $O(b\sqrt k)$ expected corrections and costs $o(bk)$ in entropy. The maximum deviation over the original list is $o(bk)$ in mean by Hoeffding. The convex minimax argument now gives one multiplier $`\lambda_j\in[0,L]`$ per block with $`t_i=hF_i-\lambda_j/2`$ there. Approximating a convex combination by a slowly growing number of list members costs $o(bk)$ in total error on the sampled sites and $o(bk)$ on the whole population after multiplying by $k/W$. The $b$ multipliers on meshes of spacing $1/k$ add only $O(b\ln k)=o(bk)$ to the log list size.

For each fixed vector on the list the ranges are contained in intervals $`[-a_j,h-a_j]`$ on the individual blocks. The [moment optimization](the-exact-loss-in-the-mean-count-on-half-of-a-random-sample.md#why-two-proportions-suffice-for-the-upper-bound) bounds each block's normalized log moment at parameter $kq$ by $\Lambda(q)+o(1)$ uniformly. Indeed for every $a$ the maximizing measure for $`\Phi_a(q)`$ has at most two points. Tilting it by $e^{qg}$ writes the objective as $q$ times the score in (5) of that note minus the relative entropy. Shifting two negative points to the right if needed bounds the score by $B(r,z)$ at the two masses used in that note. A single point gives a nonpositive objective. The cost of conditioning on distinct draws is $O(k^2/W)=o(k)$ per block.

Exponentiate (5) at $kq$, sum over the list and use independence. The exceptional set is negligible since the log ratio per block is at most $mL$. The left exponential moment is the $`b`$th power of the one-block moment. Dividing its logarithm by $bk$ proves (3).

## Above the critical rate

Still using $d\le W$, suppose $DH\to\infty$. Then

~~~math
             \frac1k\ln\mathbb E_T(2^m/Z(T))^q\longrightarrow0 .       \tag{6}
~~~

First assume $H\to0$. By convexity it suffices to prove (6) with $`Y_A`$ on a uniform $m$-set in place of $Z(T)$. Put $\rho=2^q m/W$, $a=1-2^{-q}$ and choose integers $l$ so that $Q=1-(1-\rho)^l$ satisfies $Q/H\to s$ for some fixed $`0<s<q/a`$. This is possible since $\rho/H\to0$.

With independent retention on one block denote the moment of $`Y_A^{-q}`$ at probability $u$ by $`P_W(u)`$. The inequality $`Y_{A\cup B}\le Y_A Y_B`$ holds even for overlapping sets. Thus taking $l$ independent copies and then $b=W$ consecutive blocks gives

~~~math
          P_W(\rho)^{lb}\le P_W(Q)^b\le P_{bW}(Q).
~~~

Here $d\ln(6bW)=o(bWH)$ as before. On the long list the [fractional moment law (2)](../2026-12-19/the-full-random-subset-and-fractional-moment-laws.md#statement) for fair bits, with $`Y_A^{-1}`$ bounded by collision probability, gives
$`\ln P_{bW}(Q)\le -bWQa+o(bWH)`$. Since $Q\sim l\rho$, it follows that $`\ln P_W(\rho)\le-W\rho a+o(k)`$. The log probability of the $`m`$th layer at retention $\rho$ equals

~~~math
         m(1+qL)-W\rho+o(k).
~~~

Subtracting gives $`\ln\mathbb E_m Y_A^{-q}\le -qmL+o(k)`$ as required.

If the log measure stays bounded below, the [fixed cutoff estimate](../2026-12-19/a-single-collision-or-bounded-expansion-at-one-fixed-stride.md#the-exact-cost-of-the-fixed-cutoff) gives a positive log count per site. More generally that condition alone implies (6), including in a prime cycle. Indeed the [translate count (3)](a-doubling-test-on-a-prescribed-number-of-random-powers.md#counting-long-signed-relations) shows that for every fixed $\delta>0$, the probability that an $m$-set contains a signed relation of size at least $\delta m$ is $\exp(-\omega(k))$ as $D\to\infty$. The factor in brackets there is $`O_\delta(D^{-c})`$ for some fixed $c>0$, with $\ln W=o(k)$. Otherwise deleting the support of a longest relation, allowing the empty one, leaves a dissociated set of size at least $(1-\delta)m$. This gives (6) on sending $\delta$ to zero.

## The uniform upper bound

We can follow the outer upper limit in (2) by choosing $D\to\infty$ and then arbitrarily large qualifying bit lengths separately at each $D$. Require $k\ge D$ and $W^2=o(n)$ along the diagonal, possible since $k(n)=o(\sqrt n)$. Then $\ln W=o(k)$. Take a maximizing input at each step.

If the first $W$ powers are dissociated then $Z(T)=2^m$ for every sample. Otherwise the [exact transfer on the shorter interval](a-weighted-sauer-bound-and-a-uniform-range-for-the-doubling-test.md#exact-transfer-on-the-shorter-interval) gives a nontorsion unit $\beta$ of degree $d\le W$ reducing to $x$, with all binary equalities preserved through width $W$. In particular $Z(T)$ agrees at the prime and the unit. At the longer width reduction can only decrease the count. Thus the [embedding estimate](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget) gives

~~~math
             \ln B_W\le\min(mL,WH)+\frac dW\ln(6W^2)
                       \le \min(mL,WH)+o(k).
~~~

Pass to subsequences so $DH$ has a limit in $[0,\infty]$. If it is zero, use $Z(T)\ge1$. For a finite positive limit use (3). For an infinite limit use (6). Thus the upper limit is at most $\Lambda(q)$.

Under uniform exponential growth the full log count at width $W$ is at least $cW/2$ eventually by splitting the $n$ powers into blocks of length $W$. Apply the last paragraph of the proof of (6) directly at the prime. This gives upper limit zero in that case.

## Attaining the bound if growth fails

Suppose growth fails. Choose any $`D_i\to\infty`$. By [choosing the rate before the bit length](a-doubling-test-on-a-prescribed-number-of-random-powers.md#choosing-the-rate-before-choosing-the-bit-length), there are units $`\beta_i`$ of degrees $`d_i`$ and log measures $`H_i`$ with $`D_i H_i\to h`$. At each fixed $i$ take $`n_i`$ as large as needed following the inner lower limit of $`F_{D_i}(n,q)`$. In particular take $`W^2\le n_i/i`$ and $`d_i\ln(6W^2)\le k/i`$, where $`k=k(n_i)`$ and $`W=D_i k`$. At these bit lengths there are prime reductions of order above $p^{1/3}$ as in the linked proof. Every nonzero difference through width $W^2$ has log absolute norm at most $`d_i\ln(W^2)+W^2 H_i<\ln p`$ eventually. Thus both counts are preserved.

The [full count law](../2026-12-19/the-full-random-subset-and-fractional-moment-laws.md#statement) at width $W^2$ gives $`\ln B_W=mL+o(k)`$. At width $W$ we have $`d_i\ln(6W)=o(WH_i)`$ and $`WH_i\sim mL`$. The exact moment formula now gives normalized log moment $\Lambda(q)+o(1)$ at this input. This proves the lower bound in (2) for the inner lower limits. Together with the upper bound it proves (1) and (2).
