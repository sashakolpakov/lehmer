# The sharp interval minimum for the prime fractions

Write $`q_D`$ for the proportion of primes passing the [binary count and rational rank test (1)](abel-and-tauberian-limits-for-the-degrees-of-small-binary-partitions.md) at degree $D$, with fixed sufficiently large $A,b$. Write $`q_D(B)`$ for the fraction when the lift must have some positive power of degree at most a fixed $B$. We use the [divisor expansion (1)](removing-the-totient-from-the-prime-fractions-of-binary-partitions.md#the-divisor-expansion),

```math
       q_D(B)=f_B(D)\frac{\varphi(D)}D+O_B(D^{-2}),\qquad
       f_B(D)=\sum_{k\mid D} a_B(k),\qquad \sum_k |a_B(k)|<\infty .
```

The support of $`f_B`$ is a finite union of sets of multiples, of density $`\delta_B`$. On this support $`f_B`$ lies between two positive constants depending on $B$. We will find the precise minimum over all intervals of a given length inside a dyadic range. Only the last section passes to unrestricted degrees.

## The distribution in the answer

Let $U$ be a uniform profinite integer, so $U$ is uniform modulo every positive integer with compatible reductions. Set

```math
     W_B=f_B(U)\prod_{\ell\mid U}\left(1-\frac1\ell\right),
                   \qquad f_B(U)=\sum_{k\mid U}a_B(k) .
```

Products indexed by $\ell$ use only primes. The function $`f_B`$ extends continuously by uniform convergence. Its upper and lower bounds on its periodic support persist by density of the positive integers. The product converges almost surely to a positive number since $`\sum_\ell\Pr(\ell\mid U)/\ell<\infty`$. Thus $`\Pr(W_B>0)=\delta_B`$. If $`\delta_B=0`$, the restricted fractions eventually vanish. Assume below that $`\delta_B>0`$.

For $X$ a large integer let

```math
     L=\ln\ln\ln X,\qquad
     M_B(X,T)=\min_{X\le x\le2X}\frac1T\sum_{x\lt D\le x+T}q_D(B)
```

with integral $x,T$ and $1\le T\le X$. For any fixed $`0<\tau<\infty`$, choose $\lambda>0$ by

```math
                    \mathbb E\ln^+(W_B/\lambda)=1/\tau ,
```

where $\ln^+ u=\ln\max(1,u)$. This determines $\lambda$ uniquely since the expectation is continuous, strictly decreasing below the essential supremum and unbounded at zero.

**Theorem.** The three regimes are

```math
 \begin{aligned}
 T/L\longrightarrow\tau\in(0,\infty)
     &\quad\Longrightarrow\quad
            M_B(X,T)\longrightarrow \mathbb E\min(W_B,\lambda),
 \\ T/L\longrightarrow\infty
     &\quad\Longrightarrow\quad
            M_B(X,T)\longrightarrow \mathbb E W_B,
 \\ T\longrightarrow\infty,\quad T/L\longrightarrow0
     &\quad\Longrightarrow\quad
        -\frac T L\ln M_B(X,T)\longrightarrow 1/\delta_B .
 \end{aligned}                                                         \tag{1}
```

In the second case every interval in the minimum has the indicated limit uniformly. In the first case the optimal assignment of logarithmic losses lowers each value above $\lambda$ to $\lambda$. The proof below justifies both directions of this optimization with the actual prime divisors of consecutive degrees.

## Total loss available in an interval

Write $`w_\ell=-\ln(1-1/\ell)`$ and fix $Y\ge2$. Let $`s_D=\sum_{\ell\mid D,\ \ell>Y}w_\ell`$. Uniformly for $X\le x\le2X$ and $1\le T\le X$,

```math
                     \sum_{x\lt D\le x+T}s_D\le L+O(1+T/Y).             \tag{2}
```

For primes at most $T$, use at most $2T/\ell$ multiples and sum $`2T w_\ell/\ell`$ over $\ell>Y$. Each prime larger than $T$ divides at most one integer of the interval. The product of these integers is at most $(3X)^T$. Primes larger than $Z=T\ln(3X)$ therefore cost at most $2T\ln(3X)/(Z\ln Z)$. For $`T<\ell\le Z`$ the sum over all such primes is at most

```math
                   \ln\ln Z-\ln\ln(2T)+O(1)\le L+O(1),
```

by the prime reciprocal estimate, or partial summation of the [prime number theorem with remainder](../2026-12-20/more-than-linearly-many-multipliers-with-a-matching.md#a-common-supply-of-divisors). The last inequality follows by bounding $\ln Z/\ln(2T)$ by $1+\ln\ln(3X)/\ln2$. This proves (2).

Conversely suppose $T\to\infty$ and $T=O(L)$. We may prescribe $x$ modulo any fixed positive integer $M$. For each $1\le j\le T$, prescribe $`s'_j\ge0`$ with

```math
                         \sum_j s'_j\le (1-\eta)L                   \tag{3}
```

for fixed $\eta>0$. We can choose such an $x$ in $[X,2X]$ with $`s_{x+j}\ge s'_j`$ for every $j$. Use primes between $\max(T,Y,M)$ and $\tfrac14\ln X$. Their total weight is $L-o(L)$ by the same prime reciprocal estimate. Give consecutive primes to each position until reaching its prescribed weight. Each overshoot costs $O(1/T)$, so the total is $O(1)$. For each assigned prime impose $x\equiv-j\bmod\ell$. By the prime number theorem the product of the available primes times $M$ is at most $X^{1/2}$ for large $X$. The Chinese remainder theorem gives the required $x$. Additional prime factors can only increase the loss.

## Proof of the minimum formula

Approximate $`f_B`$ by the divisor sum truncated at $k\le Y$, taking its positive part. Multiply this approximation by the factors $1-1/\ell$ with $\ell\mid D,\ \ell\le Y$ and call the resulting nonnegative periodic sequence $`w_Y(D)`$. Then uniformly in the intervals under consideration,

```math
             q_D(B)=w_Y(D)e^{-s_D}+O(\epsilon_Y)+O_B(X^{-2}),
       \qquad \epsilon_Y=\sum_{k>Y}|a_B(k)|\to0 .
```

For fixed $Y$, averages of any continuous function of $`w_Y`$ over consecutive intervals of increasing length converge uniformly to its mean at $U$, by periodicity. As $Y\to\infty$ these means converge to the corresponding means at $`W_B`$, by bounded convergence.

If $T/L\to\infty$, (2) and $0\le1-e^{-s}\le s$ show that the average error from replacing the exponential by one is $`O_B(1/Y)+o(1)`$. Let $Y\to\infty$. For $T/L\to\tau$ use, for $w,s\ge0$,

```math
                 we^{-s}+\lambda s\ge
                      \min(w,\lambda)+\lambda\ln^+(w/\lambda),
```

by minimizing the left side in $s$. Applying (2) and taking the two limits successively gives a lower bound $`\mathbb E\min(W_B,\lambda)`$, since the two terms involving $\lambda/\tau$ cancel.

For the upper bound fix $\lambda'>\lambda$. Choose the starting point modulo a period of $`w_Y`$, for instance the zero class. Prescribe $`s'_j=\ln^+(w_Y(x+j)/\lambda')`$ in (3), which depends only on this chosen class. For sufficiently large fixed $Y$ their mean is eventually below $1/\tau$ by a fixed margin, so (3) applies. The mean of $`q_D(B)`$ on the resulting interval is at most the mean of $`\min(w_Y,\lambda')`$ plus $`O(\epsilon_Y)+o(1)`$. Take the limits first in $X$, then $Y$, then decrease $\lambda'$ to $\lambda$.

For $T\to\infty$ with $T=o(L)$ retain the full support of $`f_B`$. In every interval it has $`N=\delta_B T+O_B(1)`$ members. At these degrees $`q_D(B)\gg_B e^{-s_D}`$ for $Y=2$. The prime transfer error is negligible even relative to the pointwise lower bound $\varphi(D)/D\ge1/D$. Jensen's inequality on these $N$ terms and (2) give

```math
       M_B(X,T)\gg_B \frac NT
                      \exp\left(-\frac{L+O(1+T)}N\right)
```

with $N$ taken for a minimizing interval. For the reverse bound prescribe the start modulo a period of the support, and assign $(1-\eta)L/N$ at each of the $N$ active positions and zero elsewhere. Equation (3) and the upper bound on $`f_B`$ give an average at most $`O_B(\exp(-(1-\eta)L/N))+O_B(X^{-2})`$. Now let $\eta\downarrow0$. This proves (1).

## A growing degree bound and the full fractions

Let $\delta$ be the [unrestricted logarithmic density (2)](abel-and-tauberian-limits-for-the-degrees-of-small-binary-partitions.md#the-three-limits). Then $`\delta_B\uparrow\delta`$. Indeed the support of $`f_B`$ consists of the union of multiples of the degrees at most $B$ admitting a nontorsion unit of log measure below $\rho$. One inclusion follows by taking a norm to a power field and the other by choosing a minimizing unit there, as in the [finite list argument](removing-the-totient-from-the-prime-fractions-of-binary-partitions.md#reduction-to-finitely-many-polynomials). Each fixed such union is eventually contained in the passing degrees. Conversely every sufficiently large passing degree belongs to one of these unions, and the density in (2) of the linked proof is a supremum over finite unions of multiples.

Suppose $\delta>0$ and $T\to\infty$ with $T=o(L)$. Write $M(X,T)$ for the same minimum using the full $`q_D`$. For any integer sequence $`B_D\to\infty`$ let $`M_*(X,T)`$ use $`q_D(B_D)`$. Then

```math
 \boxed{\begin{aligned}
       \limsup_{X\to\infty}-\frac TL\ln M(X,T)
       &\le\limsup_{X\to\infty}-\frac TL\ln M_*(X,T)\le\frac1\delta ,
       \\ \liminf_{X\to\infty}-\frac TL\ln M_*(X,T)
       &\ge\frac{1-\theta}{\delta}
       \quad\text{if }\limsup_{D\to\infty}
          \frac{\ln B_D}{\ln\ln\ln D}\le\theta<1 .
 \end{aligned}}                                                       \tag{4}
```

In particular the restricted minimum has exact logarithmic rate $1/\delta$ whenever $`\ln B_D=o(\ln\ln\ln D)`$ and $`B_D\to\infty`$. The upper bounds on the logarithmic rates follow by retaining each fixed $B$ in turn in (1). We prove the lower bound on the restricted rate by assigning prime divisors.

Fix $`\theta<\theta'<1`$, put $B=\lceil(\ln\ln X)^{\theta'}\rceil$, and let $R=\lceil B(\ln(2B))^5\rceil$. Then $`B_D\le B`$ throughout the range for large $X$. In the proof of the finite list bound, $d\ll B(\ln(2d))^3$ implies $d\le R$ for sufficiently large $B$. Indeed first $d\ll B^2$ by absorbing $(\ln(2d))^3\ll \sqrt d$, then substitute. For any passing input under this restriction we have $\alpha^n=\lambda$ with $n=D/d$, $d\le R$ and $`H(\lambda)<\rho`$. Every prime $\ell>R$ dividing $D$ thus divides $n$. This removes the condition $\ell-1\nmid D$ from the [estimate at one degree (3)](the-contribution-of-small-degree-powers-on-short-intervals.md#a-restriction-at-one-degree). In detail, at a degree-one reduction of $\alpha$, the image of $\lambda$ is already an $`\ell`$th power. The proof of that estimate from the splitting count onwards applies with $\lambda$ as the small unit and $R$ in place of $B$. It gives, for any assigned set of prime divisors $`\mathcal P_D`$ above $`Y_0=(1000R)^{10R}`$ of product at most $D^{1/10}$,

```math
 q_D(B_D)\le(1+o(1))\prod_{\ell\in\mathcal P_D}
                 \left(1-\frac1{\ell-1}\right)
                      +O\left(\frac{R(1000R)^{6R}}{Y_0}\right).
```

Here $R\le\ln\ln D$ eventually. The additive error is $\exp(-\omega(L))$, meaning it is smaller than $e^{-cL}$ for every fixed $c>0$ eventually.

Choose the starting residue modulo $B!$ to leave at most $`\delta_B T\le\delta T`$ offsets in the union of multiples defining $`\delta_B`$, by averaging over the starting residue. The other offsets cannot contribute by the norm to a power field. Use primes in $`(Y_0,\tfrac1{20}\ln X]`$. Their total weight $`w_\ell`$ is $(1-\theta'+o(1))L$, since $`\ln\ln Y_0=(\theta'+o(1))L`$. For any $`0<\eta<1-\theta'`$ give weight at least $(1-\theta'-\eta)L/(\delta T)$ to each eligible offset as in (3). Total overshoot is $o(1)$, and the combined modulus including $B!$ is below $X^{1/10}$ for large $X$. Thus the construction fits in every dyad and the product restriction holds. The last display bounds the average by

```math
           (1+o(1))\exp\left(-\frac{(1-\theta'-\eta)L}{\delta T}\right)
                         +\exp(-\omega(L)).
```

Let $\eta\downarrow0$ and $\theta'\downarrow\theta$ to finish (4).

The lower bound on the restricted logarithmic rate does not control the full $M$ from above. For a proof of growth it would suffice, for one threshold, that $-(T/L)\ln M$ be unbounded along any such sequence, taking $-\ln0=+\infty$. In the case $\delta>0$ even the restricted fractions already prevent that conclusion.
