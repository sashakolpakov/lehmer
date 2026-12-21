# When one power becomes hard to detect in random order

## A stopping time in the prime cycle

Let $x$ be nonzero modulo a prime $p$ and take $N\ge1$ positions $0,\ldots,N-1$. Let $m$ be the largest number of these positions on which the ordinary binary sums of powers of $x$ are all distinct. We test a single position $i$, fixed arbitrarily before sampling.

Permute the other $N-1$ positions uniformly. Start with unit mass at zero. At the step for position $j$, replace the current measure $\nu$ by

~~~math
                       (\nu+\tau_{x^j}\nu)/2 ,
~~~

where $\tau_a$ is translation by $a$. Thus $\nu$ is the law of the sum of a uniform subset of the positions processed so far. **Keep the permutation fixed when computing the law.** At step $k$, including step zero, measure

~~~math
    V_k=\frac12\sum_{z\bmod p}|\nu(z)-\nu(z-x^i)|,\qquad
    T=\min\big(\{k:V_k\le1/2\}\cup\{N\}\big).
~~~

The values $V_k$ decrease weakly by convolution. For integer counts $c_z=2^k\nu(z)$ the test $V_k\le1/2$ just says that $\sum_z\min(c_z,c_{z-x^i})\ge 2^{k-1}$.

**Theorem.** Uniformly in the prime, the multiplier, the length and the tested position,

~~~math
 \boxed{\displaystyle
     \Pr(T\le k)\le \frac{8k}m,\qquad
     \Pr(T>k)\le 4\exp\left(-\frac{(\ln2)k}{1024m}\right)
                                  \qquad(0\le k\le N).}               \tag{1}
~~~

In particular every fixed quantile strictly between zero and one, and every positive moment to its reciprocal power, are comparable to $m$. Repeated powers are allowed.

### The Abel and Tauberian comparisons

For $0\le z<1$ use the polynomial

~~~math
     G_i(z)=\sum_{k=0}^{N-1}\Pr(T>k)z^k
                 =\frac{1-\mathbb E z^T}{1-z}.
~~~

By (1), with absolute constants,

~~~math
     \boxed{\displaystyle
       G_i(z)\asymp\min\left(m,\frac1{1-z}\right),\qquad
       \sup\{k:\Pr(T>k)\ge1/2\}+1\asymp G_i(1-1/N).}                \tag{2}
~~~

For the lower bound sum up to a sufficiently small constant times $m$ where every coefficient is at least $1/2$. For the upper bound use both the exponential tail and the geometric series. The quantile and moment statements follow by the same tail estimates. In particular a lower bound on the Abel sum at a single radius gives a lower bound on the number of initial coefficients at least $1/2$.

At $N=n=\lceil\log_2p\rceil$ and $`\mathop{\mathrm{ord}}_p(x)\ge n`$, uniform exponential growth of the ordinary sums is equivalent to the following assertion concerning just translation by **one**. There are constants $0<c<1$ and $\epsilon>0$ such that, at every sufficiently large eligible input, after $\lfloor cn\rfloor$ random positions from $1,\ldots,n-1$,

~~~math
                         \Pr(V_{\lfloor cn\rfloor}>1/2)\ge\epsilon . \tag{3}
~~~

Here one may insist on $\epsilon=1/2$, decreasing $c$ if necessary. Indeed, (1) makes (3) equivalent to $m\gg n$. The ordinary count is between $2^m$ and $\sum_{j\le m}\binom nj$ by the [binary Sauer bound](#the-late-tail). The two bounds prove the equivalence.

Unconditionally the [dimension theorem (2)](../2026-12-20/linear-additive-dimension-in-an-ordinary-power-window.md#one-algebraic-lift-controls-all-choices-of-positions) gives (3) with $\epsilon=1/2$ at $\lfloor c n(\ln\ln n/\ln n)^3\rfloor$ positions for some absolute $c>0$. Obtaining (3) at a fixed positive fraction of the positions remains open.

## Any nonzero translation

For a mask $A$ write $\nu_A$ for the binary sum law on $A$ and $`O_y(A)=1-\|\nu_A-\tau_y\nu_A\|_{\rm TV}`$ for its overlap at $y$. Convolution shows that $O_y(A)$ increases weakly on adding sites. For an independent mask of density $q$ on **any sublist** of the $N$ positions and any fixed $y\ne0$,

~~~math
                     \mathbb E O_y(A)\le(2N-1)q/m .                   \tag{4}
~~~

Here is the information estimate behind (4). Take a set $D$ of $m$ positions with distinct binary sums, and any fixed noise mask $U\subseteq[0,2N-1)$. Let $W$ have law $\nu_U$. Independently take $m$ fresh fair bits $B_j$ and put $S=\sum_{j\in D} B_j y x^j$. The $2^m$ possible sums remain distinct since $y\ne0$. In nats,

~~~math
  m\ln2-\mathsf H(W)
      \le \mathsf I((B_j)_{j\in D}; S+W)
      \le\sum_{j\in D}\mathsf I(B_j;B_jyx^j+W)
      \le(\ln2)\sum_{j\in D}(1-O_{yx^j}(U)).
~~~

Indeed $\mathsf H(S+W)\ge\mathsf H(S)$. In the chain rule, revealing all the other bits only increases the information of the current bit since the bits are independent before observation. Finally a channel with conditional laws of overlap $a$ can be sampled by using the same common distribution for either input with probability $a$ and otherwise drawing from the residual law. Reporting the branch as well bounds the information by $(1-a)\ln2$.

Thus $\sum_{j\in D}O_{yx^j}(U)\le |U|$. For an independent density-$`q`$ mask $U$ on $[0,2N-1)$, restrict to the original sublist shifted by $j$. Multiplication by $x^j$ shows that the restricted overlap at $yx^j$ has the law of $O_y(A)$. Averaging proves (4).

For the permutation take $0\le k<N$ and choose $U$ uniformly with exactly $2k$ positions. For any $j$, the shifted list of $N-1$ positions other than $i$ contains at least $k$ chosen sites with probability at least $1/2$. Indeed partition the enlarged interval into that list, another list of equal length, and one leftover position. Given inclusion or exclusion of the leftover position the two counts are exchangeable and total $2k-1$ or $2k$. On the event of at least $k$ hits take a uniform $k$ of them. Conditional on this event they form a uniform $k$-set on the shifted list. Hence

~~~math
           \frac m2\,\mathbb E(1-V_k)\le2k .
~~~

Markov's inequality proves the first part of (1). The same bound works with $x^i$ replaced by an arbitrary fixed nonzero shift. At $k=N$ the probability bound is trivial.

## The late tail

For a fixed list of $s$ of the positions, the number of distinct binary sums is at most $\sum_{j=0}^m\binom sj$. Choose the lexicographically first binary word in each fiber. A set of coordinates on which all patterns occur in this family must have distinct sums. Otherwise the lexicographically later of two patterns of equal sum could be replaced by the earlier one within any representative containing it. The usual shattering bound follows by splitting the family on the last coordinate. The union of the two projected families shatters sets of size at most $m$, and the intersection shatters sets of size at most $m-1$ because the last coordinate can be added. Induction with Pascal's identity proves the count, starting from the empty family or a family of size one. Weighting the binomial expansion by $u=m/(m+s)$ bounds the count by $u^{-m}(1+u)^s$, whose logarithm is at most $m(1+\ln(1+s/m))$.

Take the longer of the two intervals from $i$ to an end, including $i$. Its length $l$ is at least $N/2$. Put an independent density-$`q`$ mask on this interval. For a fixed mask let its entropy be the entropy of its fair binary sum. By the preceding bound and Jensen the expected entropy is at most $m(1+\ln(1+Nq/m))$.

Let $J(q)$ be the expected information of a fair bit at $i$ in its sum with the independent binary noise on a density-$`q`$ mask of **all** the other sites, with the mask known. In the interval reveal the contributions to the sum successively, starting at the end far from $i$ and working towards $i$. Each included site increases the entropy of the partial sum by its information in the new sum. The preceding sites translated to that site's position relative to $i$ fit on the chosen side of $i$. Rescale by a power of $x$, then add independent noise on the remaining sites. The information can only decrease. Thus each site's expected increment is at least $qJ(q)$.

For a fixed mask the mean absolute posterior sign is the corresponding total variation $V$. By the fair-bit divergence bound the information is at least $V^2/2$ after Jensen. Consequently for $q>0$,

~~~math
    f(q):=\Pr_q(V>1/2)
       \le8J(q)\le \frac{16m}{Nq}(1+\ln(1+Nq/m)).                    \tag{5}
~~~

If $q_0=512m/N\le1$, then $f(q_0)\le1/2$. Take $a=\lfloor q/q_0\rfloor$ independent masks at $q_0$. Their union has density at most $q$ and can be enlarged to a density-$`q`$ mask. Survival on the union requires survival on each independent mask. This gives $f(q)\le2^{-a}$, and the same estimate is trivial for $q_0>1$.

Finally take $q=k/(2N)$ for $1\le k<N$. The mask size is at most $k$ with probability at least $1/2$ by Markov's inequality. Conditional on its size it is uniform. Survival is decreasing under enlargement, so $\Pr(T>k)\le2f(q)$. This proves the second part of (1), including the immediate endpoint cases.

## A short obstruction

If a position with power $-x^i$ occurs elsewhere, sampling it already gives overlap at least $1/2$. Under the order condition $`\mathop{\mathrm{ord}}_p(x)\ge N`$ this has probability $k/(N-1)$ for $N>1$ and $k<N$ when the opposite position exists. In its absence the early tail improves. The following elementary proof gives a quadratic bound even without using a higher-degree estimate.

Write $t=x^i$. Remove all positions with value $\pm t$ before forming a density-$`q`$ mask. Let $F(q)$ be the probability that $O_t\ge1/2$ and let $I_j(q)$ be the probability that changing inclusion of position $j$ changes this event. By (4), $F(q)\le4Nq/m$. For a position of value $w$ the new overlap after adding it is at most

~~~math
              O_t+\tfrac12 O_{t+w}+\tfrac12 O_{t-w} .
~~~

Indeed expand the two mixtures, bounding the minimum of the two sums by the sum of the four pairwise minima. All three shifts are nonzero. Applying (4) to the other sites and Markov's inequality gives $I_j(q)\le8Nq/m$.

Expand the event indicator in orthonormal products of the standardized inclusion bits $(B_j-q)/\sqrt{q(1-q)}$. The degree-one squared mass is $q(1-q)\sum_j I_j(q)^2$ since the event is increasing. The sum of all squared coefficients weighted by degree is $q(1-q)\sum_j I_j(q)$, by taking the conditional variance in one bit at a time. Also $\sum_j I_j(q)=F'(q)$ by differentiating in each parameter separately. The nonconstant squared mass is $F(q)(1-F(q))$. Counting all degrees above one at least twice gives

~~~math
      q(1-q)(1+8Nq/m) F'(q)\ge2 F(q)(1-F(q)).
~~~

Unless the event is empty, divide by $F(q)$ to get $(\ln F(q))'\ge2/q-24N/m$ for $0<q\le m/(16N)$. Integrating up to $m/(16N)$ gives $F(q)\ll(Nq/m)^2$ there, and the same bound is trivial at larger $q$.

Suppose now that $`\mathop{\mathrm{ord}}_p(x)\ge N`$ and $N>1$. For $1\le k<N$ take $q=2k/(N-1)$ if this is at most one. The independent mask on all other sites has at least $k$ positions with probability at least $1/6$ by the second moment bound $\Pr(Z\ge \mathbb E Z/2)\ge(\mathbb E Z)^2/(4\mathbb E Z^2)$ for a nonnegative random variable $Z$, here a binomial of mean $2k$. Couple it by first taking its size independently of the permutation. If overlap reaches $1/2$ by $k$ without using an antipode, the mask with the antipode removed succeeds whenever its original size is at least $k$. For $2k>N-1$ the quadratic bound is trivial. Thus

~~~math
   0\le\Pr(T\le k)-
       \mathbf1_{\{-x^i\text{ occurs elsewhere}\}}\,\frac{k}{N-1}
                      \ll (k/m)^2.                                     \tag{6}
~~~

In particular take $N=\lfloor n/2\rfloor$ at the original $n$-bit primes of order at least $n$, and take $i=0$. No antipode occurs for odd $p$. For every fixed $0<s<2$,

~~~math
          \boxed{\displaystyle
         \big(\mathbb E T^{-s}\big)^{-1/s}\asymp_s m.}                \tag{7}
~~~

The upper bound follows by Jensen and $\mathbb E T\ll m$. For the other direction split $T<m$ into dyadic intervals $[2^{-j-1}m,2^{-j}m)$ and sum the geometric series from (6). In particular the following estimate would prove uniform exponential growth,

~~~math
                   \sup_{p,x}\ n\,\mathbb E(1/T)<\infty .             \tag{8}
~~~

Use $n\ge2$ and the order condition above. Conversely, uniform exponential growth implies (8), since the first $n$ positions are covered by at most three translates of the shorter interval, each of dimension $m$. The dimension of a union is at most the sum of the dimensions by restricting any dissociated set to the pieces. Thus $m$ here is still comparable to the dimension at length $n$.

The [higher-degree estimate](short-deterministic-masks-and-the-early-tail.md#a-cubic-error-after-accounting-for-the-opposite-power) gives a cubic error in (6), extending (7) to every $0<s<3$. More generally it controls the early tail to any fixed power if no sufficiently short set can reach the threshold.

## Prescribing the scale and excluding all short relations

The following restriction on (3) still suffices for uniform exponential growth. We give the contrapositive, including simultaneous tests at several multipliers.

Suppose uniform exponential growth fails. Choose **any** $0<\rho<1/200$, any integer $R\ge2$ and any integer $J\ge1$ with $J\rho\le1/100$. For all sufficiently large $n$ a positive proportion of the $n$-bit primes admit a single $x$ of order greater than $p^{1/3}$ with the following properties. The proportion and onset may depend on the three parameters. Use $N=n$.

* For **every** $1\le j\le J$, there is no nonzero signed relation on at most $R$ positions among the first $n$ powers of $x^j$.
* For the same multipliers, the largest numbers $m_j$ of positions with distinct sums satisfy $m_j\asymp j\rho n$ with absolute comparison constants.
* For the stopping time $T_j$ at $x^j$, at any prescribed position and with absolute $C,c>0$,

~~~math
       \Pr(T_j\le k)\le\left(\frac{C^R k}{j\rho n}\right)^R,\qquad
       \Pr(T_j>k)\le4e^{-ck/(j\rho n)}.                               \tag{9}
~~~

These are marginal estimates, so the experiments can all use the same permutation. A mask of fewer than $R$ positions attaining the threshold would give a relation on at most $R$ positions by subtracting two sums differing by the tested power. Thus (9) follows from [the deterministic mask estimate (1)](short-deterministic-masks-and-the-early-tail.md) and the late tail, once we prove the first two claims.

By the [ordinary growth equivalence](the-time-to-recover-the-additive-energy-of-ordinary-subset-sums.md#the-two-directions-of-the-abel-test), there are nontorsion units of arbitrarily small log measure. Choose one of log measure $h$ arbitrarily small that retains its degree under every positive power, by minimizing through a degree cutoff and taking least degree in a tie. If a power merged conjugates, multiplying the conjugates in each merged class would give a unit of strictly smaller degree and no larger positive log measure, by the [minimality argument](two-fixed-intervals-for-alternating-growth-at-consecutive-powers.md#how-a-vanishing-infimum-produces-alternation). Denote the unit by $\alpha$.

We need an exponent $t$ with $\rho\le th\le2\rho$ for which $\theta=\alpha^t$ has no signed relation with at most $R$ terms at **any** width. By the [normalized sparse relation count](../2026-12-15/a-finite-sparse-multiple-test-for-the-determinant-degree-series.md#moving-to-the-kept-list-without-changing-the-degree), there are at most $O_R(h^{-1/2})$ bad exponents in total. Indeed the number of normalized minimal relations is bounded in terms of $R$, and a bad exponent divides one of their exponent gcds, each at most $\ln(\sqrt R)/h$. The interval contains $\rho/h+O(1)$ integers, so it contains a good exponent for sufficiently small $h$. Every power $\theta^j$ still has no such relation by substituting $X^j$.

Fix this unit. The [fixed-field order estimate](the-time-to-recover-the-additive-energy-of-ordinary-subset-sums.md#reduction-preserving-the-entire-pair-sumset) gives a reduction $x$ of $\theta$ of the stated order at a positive proportion of primes at each sufficiently large bit length. For $1\le j\le J$ the log measure $H_j$ of $\theta^j$ belongs to $[j\rho,2j\rho]$ by degree preservation. A nonzero signed difference at $\theta^j$ of width $n$ has log absolute norm at most $d\ln n+nH_j<\ln p$ for large $n$, where $d$ is the fixed degree. Hence every labeled binary partition transfers exactly. Finally,

~~~math
              nH_j\ll m_j\le\frac{nH_j+d\ln(5n)}{\ln2}
~~~

by the [native dimension bound (7)](../2026-12-20/linear-additive-dimension-in-an-ordinary-power-window.md#a-stride-and-its-independent-residue-classes) and the embedding count. This proves all three claims.

## A comparison on the same permutation

Here is a version with no unknown density in the test. Take $N=n$, test position zero, and use the same permutation of the other sites for $x$ and $x^J$. Let $b_J\to\infty$ with $b_J/J\to0$. For every $J$ fix a finite positive integer $R_J\ge2$, with no growth restriction. Over all $n$-bit primes and $x$ with $`\mathop{\mathrm{ord}}_p(x)>p^{1/3}`$, take

~~~math
                   D_J(n)=\max_{p,x}\Pr(T_J>b_J T_1).
~~~

In the maximum require that for each $1\le j\le J$ the first $n$ powers of $x^j$ have no signed relation on at most $R_J$ sites. Here and above a relation is nonzero. Set an empty maximum to zero.

**Dichotomy.** In both formulas the inner upper limit can be replaced by the lower limit.

~~~math
   \boxed{\displaystyle
      \lim_{J\to\infty}\limsup_{n\to\infty} D_J(n)=
        \begin{cases}
            0 & \text{under uniform exponential growth},
            \\ 1 & \text{if uniform exponential growth fails}.
        \end{cases}}                                                 \tag{10}
~~~

Under uniform growth $m_1\gg n$ by Sauer, so (1) and $T_J\le n$ give $D_J(n)\ll 1/b_J$ at large $n$. In the other case take $\rho=1/(200J)$ and $R=R_J$ in the preceding construction. Write $u=\sqrt{J/b_J}$. At its inputs,

~~~math
 \begin{aligned}
     \Pr(T_J\le b_J T_1)
        &\le \Pr(T_1>u\rho n)+\Pr(T_J\le b_Ju\rho n)
        \\ &\ll e^{-cu}+\frac{b_Ju}{J}
          =e^{-cu}O(1)+O(1/u).
 \end{aligned}
~~~

We used (1) directly, so the constants do not deteriorate with $R_J$. This proves (10) by taking $n$ large for each fixed $J$ first. No independence between the stopping times was used.

For instance take $J$ through powers of two, $b_J=\sqrt J$, $R_J=J$. It suffices to prove $D_J(n)\le1/2$ for arbitrarily large such $J$, at arbitrarily large lengths for each of them. A proof of this comparison is still missing.
