# Sparse Poisson digits carry the full entropy

A word whose expected number of ones is an arbitrarily small fixed multiple of the log number of sums still carries asymptotically that entire logarithm in Shannon entropy. Here the locations of the ones are unknown. In the [random subset law](the-full-random-subset-and-fractional-moment-laws.md#statement) the active positions are given and the randomness is in the bits on those positions.

## Statement

Let $\alpha$ run through nontorsion algebraic units of degree $d$ with $H=\ln M(\alpha)\to0$. Write $\mathsf H$ for entropy in nats. For independent digits $B_i$ of a common law let

~~~math
        S_n=\sum_{i=0}^{n-1} B_i\alpha^i,\qquad
        h=\lim_{n\to\infty}\frac{\mathsf H(S_n)}n
          =\inf_{n\ge1}\frac{\mathsf H(S_n)}n .
~~~

The limit and infimum agree by concatenation and subadditivity.

**Theorem.** For every fixed $\lambda>0$, with either Poisson or Bernoulli digits of mean $\lambda H$,

~~~math
                \boxed{\quad h/H\longrightarrow 1.\quad}             \tag{1}
~~~

In particular the lower bound holds at **every** width. If $n\to\infty$ and $d\ln n=o(nH)$, put $M=nH$. Then

~~~math
  \boxed{\displaystyle
   \mathsf H\left(\sum_{i\in J_k}\alpha^i\right)=M+o(M)
       \qquad(\lambda M\le k\le n-\lambda M),}                     \tag{2}
~~~

uniformly for a uniform $k$-subset $J_k$ of the $n$ positions. The same conclusion holds for sums of $k$ independent uniform powers with replacement when $\lambda M\le k\le n$.

In the [selected prime cycles](the-full-random-subset-and-fractional-moment-laws.md#statement) under failure of uniform exponential growth, (2) without replacement holds with $M$ the log number of ordinary sums in the original prime. Indeed all binary collisions agree and $nH\sim M$, so one can use $\lambda/2$ in the unit estimate. The [one-sided result at every prime](sparse-shannon-entropy-in-every-set-of-prime-cycle-powers.md#statement) also permits arbitrary sets of available positions.

## The entropy budget

Suppose the digits are integer valued with $\mathbb E\sum_i |B_i|\le Cn$. Condition on the integer $V=\sum_i |B_i|$. At each embedding with image $z$ of $\alpha$ the sum has modulus at most $V\max(1,|z|)^n$. Distinct values differ by at least one at some embedding by the nonzero integral norm. Cover the real intervals and complex disks, counting one disk per conjugate pair, by cells of diameter less than one. This gives at most $e^{nH}(6(V+1))^d$ possibilities. The entropy of a nonnegative integer of mean $v$ is at most

~~~math
       G(v)=(1+v)\ln(1+v)-v\ln v\le 1+\ln(1+v)
~~~

by comparison with a geometric law. Hence by Jensen

~~~math
          \mathsf H(S_n)\le nH+d\ln(6(1+Cn))+G(Cn).                 \tag{3}
~~~

In particular $h\le H$ for all the independent laws used below.

## An auxiliary sum with few independent steps

We first record exactly what we need from the [pressure proof](the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#selecting-the-two-sets-of-roots). Fix $0<\epsilon<1/10$. From any subsequence one can extract a further subsequence and an integer $K$ with the following property. For **any** fixed $\theta>0$, at every sufficiently late unit and all sufficiently large widths $w$ at that unit, there are independent steps $Y_j$ with

~~~math
  \begin{aligned}
    Y&=\sum_jY_j,\qquad
     \mathsf H(Y)\ge(1-C_1\sqrt\epsilon)wH,
    \\ \sum_j\Pr(Y_j\ne0)&\le\theta wH .
  \end{aligned}                                                     \tag{4}
~~~

Here $C_1$ is absolute. Each possible nonzero step is a sum of at most $K$ signed powers with indices in $[0,w)$, allowing repetitions. In particular $K$ is fixed **before** $\theta$.

To see this, use the grid selection and the remaining set in (2) of the pressure proof. The hypothesis for constructing the polynomial labels there holds at $t=2H$ with $b=1/3$ by the [proved pressure limit](the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#statement). Use (3) and (4) of that proof, taking $K$ to bound the sums of absolute coefficients of all the labels. The retained grid mass $h'$ and remaining mass $g$ satisfy $h'+g\ge(1-3\epsilon)H$. Choose the working width to be $w$ less the maximum label degree. All width losses are bounded at the fixed unit and fixed schedule parameters.

Use the [deterministic schedule](the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#a-deterministic-schedule-for-random-steps) with every outer sign fixed to $+1$. Each step uses just its own rounding or coin, giving independence. The signs inside the polynomial labels remain. The observation in that proof now has entropy $\mathsf H(Y)$ since the recorded signs are constant. The [information lower bounds (10) and (14)](the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#one-observation-and-two-information-sums) apply unchanged. The rule of maximizing a character mean was used only in the upper bound (9).

For clarity, take the width limit first. The count $l$ of grid steps satisfies $\limsup_w l/(wH)\le 2/\ln(1+\epsilon\delta^2)$ by (8) there. The expected number of occupied coins is at most $wH/L$. The lower bounds give

~~~math
 \begin{aligned}
  \liminf_{H\to0}\liminf_{w\to\infty}\frac{\mathsf H(Y)}{wH}
  \ \ge\ &1-O(\sqrt\epsilon+1/\sqrt L)
    \\ &-\frac{2\left(\ln(2C)+4\sqrt{Q_*\ln(2\lceil\delta\rceil+4)}\right)}
                 {\ln(1+\epsilon\delta^2)} .
 \end{aligned}
~~~

The first constant is absolute, $`Q_*`$ is fixed after $L$ and $C$ stays bounded as $\delta$ increases. First choose $L$ large, then $\delta$ large, making both step fractions less than $\theta/3$ and the two additional entropy losses at most $\sqrt\epsilon$ each. This proves (4), allowing slack in $C_1$. Empty families contribute zero.

## The cost of translating Poisson noise

At width $n$ write $X_t$ for a sum of positive Poisson digits of mean $t$ and $`W_t=X_t-X'_t`$ with an independent copy. Put $u(t)=\mathsf H(W_t)$. We use $D(A\Vert B)$ for the relative entropy of the two laws. For $0\le s<t$,

~~~math
   \sum_{i\lt n}\sum_{\pm}D(W_t\pm\alpha^i\Vert W_t)
                  \le\frac{u(t)-u(s)}{t-s}.                        \tag{5}
~~~

Indeed, with fresh independent noise of duration $a>0$, the increment $u(t+a)-u(t)$ equals the mutual information of that noise with the total. For fixed $a$ this decreases in $t$ by data processing. Hence it is at most $(u(t)-u(s))/\lfloor(t-s)/a\rfloor$ for $a<t-s$. Express the mutual information as the average relative entropy of the translated laws against $W_{t+a}$. The events of a single jump of each sign at each site give the lower bound

~~~math
            a e^{-2na}\sum_{i\lt n}\sum_{\pm}
                 D(W_t\pm\alpha^i\Vert W_{t+a}).
~~~

Divide by $a$ and let $a\downarrow0$ at fixed $n$. The laws converge in total variation by the coupling. Lower semicontinuity follows by taking the supremum over finite partitions, proving (5).

If $v=\sum_{b=1}^k e_b\alpha^{i_b}$ with $e_b=\pm1$ and $k\le K$, split $W_t$ into $K$ independent copies of $W_{t/K}$. Shift a separate copy for each summand and then add. Data processing gives

~~~math
      D(W_t+v\Vert W_t)
         \le\sum_{b=1}^k D(W_{t/K}+e_b\alpha^{i_b}\Vert W_{t/K}).    \tag{6}
~~~

## Transferring the entropy to ordinary digits

Fix $\lambda>0$ and set $t=\lambda H$. Take $w=\lfloor(1-\epsilon)n\rfloor$ and use the independent sum (4), independent also of $W_t$. For each integer $0\le a\le n-w$,

~~~math
 \begin{aligned}
   \mathsf H(Y)&\le \mathsf H(W_t+\alpha^a Y)
      \\ &\le u(t)+\sum_j\mathbb E_{Y_j}
                 D(W_t+\alpha^a Y_j\Vert W_t).
 \end{aligned}                                                       \tag{7}
~~~

The first inequality follows by conditioning on $W_t$. Each entropy increment on the right is at most the increment from adding that step to $W_t$ alone, since previous independent steps give extra noise. This last increment is mutual information. Comparing each shifted law to $W_t$ instead of their mixture adds the nonnegative divergence of the mixture from $W_t$.

Average (7) over $a$. For any single term of a fixed label, (5) at $t/K$ with $s=0$ bounds its mean cost in (6) by $K u(t/K)/((n-w+1)t)$. By (3) this is at most $(1+o_n(1))K/(\epsilon\lambda)$ at the fixed unit. Zero steps are free. Thus

~~~math
  (1-C_1\sqrt\epsilon)wH
      \le u(t)+(1+o_n(1))\frac{K^2\theta}{\epsilon\lambda} wH .
~~~

Take the width limit, then the lower limit along the extracted subsequence. We may send $\theta$ to zero since $K$ was chosen first. Starting with a subsequence attaining the original lower limit and sending $\epsilon$ to zero gives

~~~math
       \lim_{H\to0}\lim_{n\to\infty}
                \frac{\mathsf H(W_{\lambda H})}{nH}=1.              \tag{8}
~~~

For positive digits take independent $X,Y,Z$ of law $X_t$. The pair $(X+Z,Y+Z)$ determines $X-Y$. Given this difference the pair has entropy at least $\mathsf H(Z)$, as seen by conditioning further on $X,Y$. Therefore

~~~math
         2\mathsf H(X_{2t})\ge \mathsf H(W_t)+\mathsf H(X_t).
~~~

Let $a(\lambda)$ be the lower limit as $H\to0$ of the positive Poisson entropy rate divided by $H$. By (8), $a(\lambda)\ge(1+a(\lambda/2))/2$. Iterating any fixed number $j$ of times gives $a(\lambda)\ge1-2^{-j}$. This proves (1) for positive Poisson digits.

For the Bernoulli law, couple a Poisson digit of mean $t$ to its indicator of being positive and promote enough zeros independently to ones to get mean $t$. The expected absolute discrepancy is $2(t-1+e^{-t})=O(t^2)$. Its entropy is $O(t^2\ln(1/t))$ by the bound $G$ on the magnitude and at most $\ln2$ per nonzero sign. Knowing the vector of discrepancies converts either sum into the other, so the entropy rates differ by $o(H)$. This finishes (1).

## From a generating function to each size

For uniform sampling without replacement put $b_k=\mathsf H(\sum_{i\in J_k}\alpha^i)$. The law of a Bernoulli sum is the binomial average of the laws at fixed sizes. Its entropy lies between the average of $b_k$ and that average plus the entropy of the size. We need a one-sided estimate to return from this average to individual sizes.

If $j\le k\le n/2$, split a uniform $k$-subset into uniform disjoint parts $U,V$ of sizes $j,k-j$. Conditioning the sum on $V$ and using data processing gives

~~~math
      b_k\ge b_j-\mathsf I(U;V),\qquad
      \mathsf I(U;V)=\ln\frac{\binom nj}{\binom{n-k+j}j}
                       \le j\ln2.                                  \tag{9}
~~~

The last inequality follows from the product of $j$ ratios, each at most $n/(n-k+1)$.

Fix $0<c<\lambda$. Use mean digit $cH$, and let $T$ be the number of ones. By (1), $\mathbb E b_T\ge M-o(M)$ because $\mathsf H(T)=O(\ln n)=o(M)$. All $b_j\le M+o(M)$ by the embedding count. Since $\Pr(T>\lambda M)=o(1)$, averaging (9) gives

~~~math
         b_k\ge M-o(M)-cM\ln2\qquad(\lambda M\le k\le n/2).
~~~

Let $c\downarrow0$. Complementation gives the other half of (2).

For sampling with replacement condition the Poisson sum of mean digit $cH$ on its total count $T$. This gives independent uniform draws, and their sum entropy is nondecreasing in the number of draws. For $j>k$ it is at most $\lceil j/k\rceil$ times the entropy at $k$ by subdivision. As $T$ has mean $cM$ and variance $cM$, $\mathbb E\lceil T/k\rceil\le1+o(1)$ uniformly for $k\ge\lambda M$ by Cauchy–Schwarz on $T>k$. The lower bound follows as before and (3) gives the stated upper bound.
