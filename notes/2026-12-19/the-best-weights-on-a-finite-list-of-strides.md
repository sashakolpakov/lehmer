# The best weights on a finite list of strides

The [equally weighted and exponential averages](abel-and-cesaro-averages-of-all-strides-at-the-full-bit-length.md) control a positive fraction of losses on lists growing like a power greater than one of $\ln\ln N$. If we can choose the weights, a list of length $O(\ln\ln N)$ suffices. We compare **every** probability distribution with a single explicit choice. The cost of changing the degree cutoff has a summable bound.

## A finite problem

Use [the counts (1)](abel-and-cesaro-averages-of-all-strides-at-the-full-bit-length.md#the-finite-counts) at every prime $p$ of bit length $n\le N$ and $y$ of order at least $n$. Thus $S$ is the log binary count on all $n$ powers, $Q$ the loss on doubling the word, and $U_k$ the largest translated intersection at any $`k`$th root of $y$. Fix sufficiently small absolute $\eta>0$, require $\eta/3\le S/n\le\eta$, and use either the coefficient or its positivity indicator,

~~~math
  b_k=\left(1-\frac{S-\ln U_k+Q}{\min(\eta/8,1/k)\ln p}\right)_+,
              \qquad \text{or}\qquad \mathbf 1_{\{b_k>0\}} .
~~~

For $X\ge2$ choose probability weights $w_k$ on the integers $2\le k\le X$. Define

~~~math
       M_N(w)=\sup_{p,y}\sum_{2\le k\le X}w_k b_k,\qquad
       V_N(X)=\inf_w M_N(w),
~~~

with zero for an empty supremum. The weights are chosen **before** seeing the prime and the multiplier.

Write $\Lambda(k)=\ln q$ when $k$ is a positive power of a prime $q$, and zero otherwise. Set

~~~math
       \psi(X)=\sum_{k\le X}\Lambda(k)
               =\ln\mathop{\rm lcm}(1,\ldots,\lfloor X\rfloor),
                  \qquad w_k^*=\Lambda(k)/\psi(X).
~~~

Let $H_N$ be the least positive log measure among nontorsion units of degree at most $N$. Put $B_N=\max(0,\ln(\eta/H_N))$ and $D_N=\lfloor N/(\ln N)^7\rfloor$ for large $N$.

**Theorem.** Uniformly for $X\ge2$ and large $N$,

~~~math
 \boxed{\begin{aligned}
   \min\!\left(1,\frac{B_{D_N}}{\psi(X)}\right)
       -O_\eta\!\left(\frac1{\sqrt X}+\frac1{(\ln N)^3}\right)
        &\le V_N(X)\le M_N(w^*)
        \\ &\le\min\!\left(1,\frac{B_N}{\psi(X)}\right).
 \end{aligned}}                                                       \tag{1}
~~~

In the indicator version the error $O_\eta((\ln N)^{-3})$ can be omitted. Also

~~~math
                  \sum_{N\ {\rm large}}
                  \frac{B_N-B_{D_N}}{N\ln N}<\infty.                  \tag{2}
~~~

Thus for arbitrary $X_N\to\infty$, outside a set of indices with finite sum of $1/(N\ln N)$, both $V_N(X_N)$ and $`M_N(w^*)`$ differ by $o(1)$ from $\min(1,B_N/\psi(X_N))$. The same exceptional set works for every choice of $X_N$.

### An exponential bound on a shorter test

For any fixed $a>0$ let $X_N$ be the first integer with $\psi(X_N)\ge a\ln\ln N$. Then

~~~math
         X_N\asymp_a\ln\ln N,\qquad
             \psi(X_N)=a\ln\ln N+o(\ln\ln N).
~~~

Indeed $\psi(X)\ll X$ by the [factorial estimate](abel-and-cesaro-averages-of-all-strides-at-the-full-bit-length.md#the-two-averages-of-divisors) and $\psi(X)\ge\lfloor X\rfloor\ln2-\ln(\lfloor X\rfloor+1)$ since each binomial coefficient in that row divides the lcm. This divisibility follows by the factorial valuation formula. Each prime power contributes at most one to the valuation at its prime. Each jump in $\psi$ costs at most $\ln X$.

Take $a=6$ and $N=n$. For some absolute $c>0$, any fixed $\epsilon>0$ and all sufficiently large $n$, at every prime of that bit length and every eligible $y$,

~~~math
  \boxed{\displaystyle
     \sum_{\substack{2\le k\le X_n
        \\ S-\ln U_k+Q<\min(S/2,(\ln p)/k)}} w_k^* >
                       \tfrac12+\epsilon
                 \quad\Longrightarrow\quad |B|\ge e^{cn}.}           \tag{3}
~~~

Indeed under $S/n\le\eta$ the indicated strides divide one integer of log size at most $B_n\le3\ln\ln n+O(1)$ by the [alternative threshold in (6)](abel-and-cesaro-averages-of-all-strides-at-the-full-bit-length.md#the-restriction-on-all-the-exceptional-strides) and the [degree estimate](abelian-subfields-and-the-relations-at-all-later-powers.md#the-height-estimate). Their total weight is at most $B_n/\psi(X_n)$. This proof uses no lower rate cutoff.

## Comparing all distributions

For arbitrary weights put

~~~math
      P_w(b)=\max_{\substack{L\ge1\ {\rm integer}\\\ln L\le b}}
                              \sum_{k\mid L,\ k\ge2}w_k ,
~~~

taking the weights to vanish outside their range. The following holds even without restricting the largest stride, for any probability on integers at least two:

~~~math
     P_w((B_{D_N}-\ln5)_+)-O_\eta((\ln N)^{-3})
           \le M_N(w)\le P_w(B_N).                                   \tag{4}
~~~

The right side follows from the common divisor constraint. For the left side there is nothing to prove for $L=1$. Otherwise $LH_{D_N}\le\eta/5$. Use the [uniform construction through (7)](abel-and-cesaro-averages-of-all-strides-at-the-full-bit-length.md#a-uniform-construction-in-the-other-direction) with this particular $L$, choosing the unit to be of least degree with $LH(\delta)<\eta/4$. The proof there works with degree $d\le D_N$, since $D_N\ln N=o(N)$. It gives an input of exactly $N$ bits and

~~~math
           S-\ln U_k+Q\ll d\ln(2N)\qquad(k\mid L,\ k\ge2).
~~~

The degree estimate gives $L\ll_\eta(\ln N)^3$. Multiplying the last bound by $\max(8/\eta,k)/\ln p$ therefore costs $O_\eta((\ln N)^{-3})$ at worst. All divisors succeed, with this error for the continuous coefficients and zero error for the indicators. This proves (4).

### A random divisor covering the whole range

For $`w^*`$ we have $`P_{w^*}(b)\le\min(1,b/\psi(X))`$, since $\sum_{k\mid L}\Lambda(k)=\ln L$. Conversely for **any** $w$ on $[2,X]$ we claim

~~~math
                P_w(b)\ge \min(1,b/\psi(X))-O(X^{-1/2}).             \tag{5}
~~~

For $b\ge\psi(X)$ take the whole lcm. In the other case first include in $L$ the largest power through $X$ of each prime through $\sqrt X$. The log cost $A$ is $O(\sqrt X)$, since each costs at most $\ln X$ and the number of such primes is $O(\sqrt X/\ln X)$ by $\psi(t)\ll t$, separating primes at $X^{1/4}$. If $b\le A+\ln X$ the claim already follows from nonnegativity after enlarging the constant.

Otherwise partition a circle of length $\psi(X)-A$ into intervals of lengths $\ln q$ for the primes $\sqrt X<q\le X$. Pick a uniform starting point and a forward arc of length $b-A$. Include each prime whose whole interval is covered. The total log cost is at most $b$. Any given such prime is included with probability at least

~~~math
          \frac{b-A-\ln X}{\psi(X)-A}
                           \ge b/\psi(X)-O(X^{-1/2}).
~~~

An integer through $X$ needs at most one of these large primes, to exponent one. Its other prime powers were included deterministically. Thus each integer divides the chosen $L$ with at least the indicated probability. Taking the weighted expectation proves (5), and combining (4) and (5) gives (1).

## Summing the cutoff error

The sequence $B_j$ is nondecreasing and $O(\ln\ln j)$ at large $j$. Write $\delta_j=B_j-B_{j-1}$. In the sum (2) a term $\delta_j$ occurs only for $N\ge j$ and $N/(\ln N)^7<j$. For large $j$ these imply $N<j^2$ by monotonicity of the latter function and then $N<j(2\ln j)^7$. The total weight of the interval is $O(\ln\ln j/\ln j)$. Thus (2) follows by summing

~~~math
                    \sum_{j\ {\rm large}}\delta_j
                                    \frac{\ln\ln j}{\ln j}.
~~~

Indeed on $e^{2^l}\le j<e^{2^{l+1}}$ the sum of the increments is $O(l+1)$ and the factor is $O((l+1)2^{-l})$. Outside the set where $B_N-B_{D_N}>1$, equation (1) therefore has an additional error of at most $1/\psi(X)$ on replacing the lower cutoff by $N$.

### At the scale of the degree exponent

Take $a>3$ and $X_N$ as in (3) with general $a$. For **either** $Z_N=V_N(X_N)$ or $`Z_N=M_N(w^*)`$ one has

~~~math
 \begin{aligned}
     a\limsup_{N\to\infty}Z_N
             &=\limsup_{N\to\infty}\frac{\ln(1/H_N)}{\ln\ln N},
      \\ a\liminf_{N\to\infty}Z_N
             &=\liminf_{N\to\infty}\frac{\ln(1/H_N)}{\ln\ln N}.
 \end{aligned}                                                        \tag{6}
~~~

There is no exceptional set in (6). The cutoff $D_N$ eventually visits every integer, since the derivative of $t/(\ln t)^7$ is eventually between zero and one. Also $\ln\ln D_N\sim\ln\ln N$, $B_N=\ln(1/H_N)+O_\eta(1)$ and $B_N\le3\ln\ln N+O(1)$, so (1) proves both assertions. Thus improving the worst limiting fraction at $a=6$ from $1/2$ by any fixed amount improves the exponent three in the degree bound. A bound on $B_N$ itself, equivalent to a saving for some fixed finite list, remains open.
